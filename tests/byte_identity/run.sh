#!/usr/bin/env bash
#
# The byte-identity check: does this tree's chain write the same bytes as a base commit's?
#
# A refactor that claims "the output does not change" runs this before it merges. It builds acol
# twice, once from <base> and once from the working tree, both as release-lsm. Both binaries run the
# same mass-spec chain from the same seed, in the same directory, one after the other. Then every
# output file is compared byte for byte. Only `*.log` is left out, because it holds wall-clock
# timings and a fresh ntfy topic.
#
# Why one directory: acol writes absolute input paths and the --out prefix into `acol.parameters`
# and `acol_config.txt`. Two runs in two directories differ there and nowhere else. The work
# directory lives under this tree's build/, so two worktrees can run the check at the same time.
#
# Why one thread: the assignment update draws from a per-thread generator, and `--numThreads` sets
# its thread count too. There is no separate option. More than one thread makes the trace depend
# on the schedule.
#
# The fixture is a small two-filter scenario from model_validation, frozen here so the check needs
# no Python:
#
#   uv run python simulate_independent.py --number_of_species 31 --number_of_molecules 63 \
#       --mass_spec two_filter --seed 42
#
# The chain pins both node states and starts the field from the simulated one. It updates the
# field, the filter probabilities, the contamination probability and the mass-spec assignments.
#
# Each binary reads the fixture of its own commit. A change of an input format changes the fixture
# with the loader, and the check then compares the same data in two formats.
#
# The base commit is checked out as a detached worktree under build/byte-identity/base and kept
# there, so a rerun rebuilds only what changed.
#
# Usage:  pixi run byte-identity [<base>]      (default base: main)
#
# Environment:
#   ACOL_BYTE_IDENTITY_ITERATIONS  chain length  (default 400)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
BASE_REF="${1:-main}"
ITERATIONS="${ACOL_BYTE_IDENTITY_ITERATIONS:-400}"
PRESET=release-lsm
WORKDIR="$ROOT/build/byte-identity"
BASE_TREE="$WORKDIR/base"
RUNDIR="$WORKDIR/run"

if [[ -z "${CONDA_PREFIX:-}" ]]; then
    echo "error: no pixi environment; run this through pixi, e.g. 'pixi run byte-identity'" >&2
    exit 1
fi
if ! [[ "$ITERATIONS" =~ ^[0-9]+$ ]] || ((10#$ITERATIONS == 0)); then
    echo "error: ACOL_BYTE_IDENTITY_ITERATIONS must be a positive integer, but is '$ITERATIONS'" >&2
    exit 1
fi
BASE_COMMIT="$(git -C "$ROOT" rev-parse --verify "$BASE_REF^{commit}")"

# ---------------------------------------------------------------------------
# Build both binaries
# ---------------------------------------------------------------------------

# Configure only once per directory. Re-running cmake makes FetchContent check coretools and
# stattools again, and ninja re-runs it by itself when CMakeLists.txt changes.
build_acol() {
    local tree="$1"
    if [[ ! -f "$tree/build/$PRESET/CMakeCache.txt" ]]; then
        (cd "$tree" && cmake --preset "$PRESET" >/dev/null)
    fi
    (cd "$tree" && cmake --build --preset "$PRESET" --target acol)
}

if [[ -d "$BASE_TREE" ]]; then
    git -C "$BASE_TREE" checkout --quiet --detach "$BASE_COMMIT"
else
    mkdir -p "$WORKDIR"
    git -C "$ROOT" worktree add --quiet --detach "$BASE_TREE" "$BASE_COMMIT"
fi
"$ROOT/tools/copy_checkouts.sh" "$ROOT" "$BASE_TREE"

echo "==> building the base binary ($BASE_REF, ${BASE_COMMIT:0:7})"
build_acol "$BASE_TREE"
echo "==> building this tree's binary"
build_acol "$ROOT"

# ---------------------------------------------------------------------------
# Run the same chain with each binary
# ---------------------------------------------------------------------------

FIXTURE=(species.txt molecules.txt species_papers.txt molecules_papers.txt
         simulated_lotus.tsv simulated_simple_data.tsv simulated_ms_data.tsv
         simulated_Y.txt simulated_Z_species.txt simulated_Z_molecules.txt)

run_chain() {
    local tree="$1" side="$2"
    local binary="$tree/build/$PRESET/acol"
    rm -rf "$RUNDIR"
    mkdir -p "$RUNDIR/out"
    cp "${FIXTURE[@]/#/$tree/tests/byte_identity/}" "$RUNDIR/"
    echo "==> $side: infer"
    (cd "$RUNDIR" && "$binary" infer \
        --out ./out/acol \
        --tree_species species.txt --tree_molecules molecules.txt \
        --species_paper_counts species_papers.txt \
        --molecules_paper_counts molecules_papers.txt \
        --lotus simulated_lotus.tsv --simple_data simulated_simple_data.tsv \
        --epsilon_simple_model 0.05 --gamma 1.1 --epsilon 0.001 \
        --error_probability 0.05 --error_probability_prior_rate 20.0 \
        --epsilon_prior_parameters 1,999.0 --gamma_prior_parameters 1,0.9090909090909091 \
        --iterations "$ITERATIONS" --burnin 100 --numBurnin 2 \
        --fixedSeed 42 --numThreads 1 \
        --writeBurnin --write_joint_log_prob_density \
        --set_Y simulated_Y.txt \
        --set_species_Z simulated_Z_species.txt --set_molecules_Z simulated_Z_molecules.txt \
        --Z.update false \
        --ms_data simulated_ms_data.tsv --ms_unknown_rate 0.15415058210784313 \
        --ms_outside_rate 0 --filter_proba_prior_parameters 0.5,0.5 \
        --write_assignment_posterior --write_Y_trace >/dev/null)
    rm -rf "$WORKDIR/out-$side"
    mv "$RUNDIR/out" "$WORKDIR/out-$side"
}

run_chain "$BASE_TREE" base
run_chain "$ROOT" this
rm -rf "$RUNDIR"

# ---------------------------------------------------------------------------
# Compare every file both sides wrote
# ---------------------------------------------------------------------------

# A file one side wrote and the other did not is a divergence in its own right, so the file lists
# are compared before the contents. `|| true` keeps `pipefail` from aborting on an empty grep.
base_list="$(cd "$WORKDIR/out-base" && ls -1 | grep -Ev '\.log$' | sort || true)"
this_list="$(cd "$WORKDIR/out-this" && ls -1 | grep -Ev '\.log$' | sort || true)"
if [[ "$base_list" != "$this_list" ]]; then
    echo "FAIL: the two sides wrote different files" >&2
    diff <(echo "$base_list") <(echo "$this_list") >&2 || true
    exit 1
fi
if [[ -z "$base_list" ]]; then
    echo "FAIL: neither side wrote anything to compare" >&2
    exit 1
fi

failed=0
n_files=0
while IFS= read -r file; do
    n_files=$((n_files + 1))
    if ! cmp -s "$WORKDIR/out-base/$file" "$WORKDIR/out-this/$file"; then
        echo "FAIL: $file differs" >&2
        diff "$WORKDIR/out-base/$file" "$WORKDIR/out-this/$file" | head -20 >&2 || true
        failed=1
    fi
done <<<"$base_list"

((failed == 0)) || exit 1
echo "byte-identical: $n_files files, against $BASE_REF (${BASE_COMMIT:0:7})"
