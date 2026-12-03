#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$SCRIPT_DIR/.."

MODE="${ACOL_MODE:-release}"
FLAGS="${ACOL_DATA_FLAGS:-lm}"
# The prior on the LOTUS false-record rate epsilon: Beta(4, 1.5e6), mean about 2.7e-6. The LOTUS
# manual check found 97 of 100 records true (Rutz et al. 2022, eLife 11:e70780), so the false share
# is Beta(4, 98) under a uniform prior. Its mode, 3/100, times 313,075 records over about 3.51e9
# cells (24,787 species leaves x 141,619 molecule leaves) is 2.7e-6. The prior takes only the shape
# 4 from Beta(4, 98) and sets beta so that its mean is that mode-derived value. It is a lower bound
# on epsilon: the check asks whether the cited paper reports the pair, not whether the paper is
# right.
EPSILON_PRIOR="4,1.5e6"
# Start epsilon at the prior mean: from the default start, 0.001, the chain moves slowly under
# this prior.
EPSILON_START="2.7e-6"
# The unknown rate rho: the unknown molecule's weight per structure proposed for a feature
# (ADR-0018). 1.4 is 122, the unknown weight ADR-0018 reads off the held-out odds, over the mean
# of about 87 rows per feature there. It is an input, not an estimate. Its source is to be the
# pending refit of c = rho * n_f in feature-probabilities (`evaluate-calibration`), with outside
# structures counted as listed. Every held-out feature there has a molecule, so that refit is a
# lower bound on rho (ADR-0020).
MS_UNKNOWN_RATE="${ACOL_MS_UNKNOWN_RATE:-1.4}"
# The outside rate tau: the factor on an outside structure's likelihood ratio in the unknown
# weight of its feature (ADR-0020). No data set measures it and it has no default. Set it to the
# mean detection odds of the in-tree candidates in a pilot run and check it against 0.01, 0.1
# and 1; model_validation/README.md, "Inputs for real data", gives the procedure.
MS_OUTSIDE_RATE="${ACOL_MS_OUTSIDE_RATE:?set ACOL_MS_OUTSIDE_RATE to the outside rate tau (ADR-0020)}"

cd "$ROOT"
pixi run build "$MODE-$FLAGS"
ACOL="$ROOT/build/$MODE-$FLAGS/acol"

cd "$SCRIPT_DIR"
# The binary is linked against the environment's libstdc++ and carries no rpath, so it has to be
# launched inside the environment or the loader takes the system one.
#
# `samply record --save-only` writes ./profile.json.gz and opens nothing. The profile is only as
# useful as the symbols it is read with, so do not rebuild the binary before reading it: samply
# stores addresses, and `pixi run build` relinks them somewhere else.
pixi run "$ACOL" infer \
    --out ./test_out/acol \
    --tree_species species.tsv \
    --tree_molecules molecules.tsv \
    --lotus lotus.tsv \
    --species_paper_counts species_paper_counts.tsv \
    --molecules_paper_counts molecules_paper_counts.tsv \
    --iterations 5000 \
    --numThreads 32 \
    --ms_data ms_data.tsv \
    --ms_unknown_rate "$MS_UNKNOWN_RATE" \
    --ms_outside_rate "$MS_OUTSIDE_RATE" \
    --epsilon_prior_parameters "$EPSILON_PRIOR" \
    --epsilon "$EPSILON_START"
