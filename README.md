# Metabolite inference

## Compiling the repo

The build is driven by [`pixi`](https://pixi.sh), which wraps cmake and takes care of the conda
environment for you. Install the one prerequisite once:

```bash
brew install pixi          # or: curl -fsSL https://pixi.sh/install.sh | bash
```

Then clone the repo and create the build environment:

```bash
git clone https://github.com/anticipated-chemistry-of-life/markov-random-field
cd markov-random-field
pixi install
```

`pixi install` creates (or updates) the environment in `.pixi/envs/default` with cmake, ninja, a
compiler toolchain and the third-party libraries, as `pixi.toml` lists them. Every task runs inside
that environment, so there is nothing to activate by hand; `pixi shell` opens a shell in it.

`coretools` and `stattools` are no longer git submodules: cmake checks them out via `FetchContent`
on the first configure.

Armadillo and fmt come from the pixi environment. The cmake presets (`CMakePresets.json`) set
coretools' own switches `FETCHARMA=OFF` and `CONDA=ON`, so coretools finds the installed armadillo
and fmt instead of downloading them into `coretools/arma` and `coretools/fmt`. Every task configures
through the presets; a configure that does not use them keeps coretools' defaults and downloads
both.

### Building and running

```bash
pixi run build                # debug build of acol (preset debug-ls)
pixi run build release-ls     # release build
pixi run simulate             # build, then acol simulate
pixi run infer                # build, then acol infer
pixi run run                  # build and run acol with no task name
pixi run test                 # build and run the unit tests (preset debug-lsm)
pixi run test release-lsm     # ... in release mode
```

Every task takes one argument, the name of a preset in `CMakePresets.json`, and the preset decides
the build. It is a typed task argument, so everything meant for the executable goes after `--`:

```bash
pixi run infer release-ls -- --out results/acol --numThreads all
```

is the same as running `acol infer --out results/acol --numThreads all` from a release build.
`pixi run run` is the same binary with no task name in front, for the runs that name neither.

### Choosing the preset

A preset is named `<mode>-<sources>`. The mode is `debug` (no optimisation, assertions on),
`release` (-O3), or `profile` (see [Profiling](#profiling)). The sources are which data sources get
compiled in, a compile-time decision, spelled in l, s, m order:

| letter | cmake option       | data source             |
| ------ | ------------------ | ----------------------- |
| `l`    | `-DLOTUS=ON`       | LOTUS data              |
| `s`    | `-DSIMPLE_DATA=ON` | simple error model data |
| `m`    | `-DUSE_MS_DATA=ON` | mass spec data          |

The sets are `l`, `s`, `ls`, `lm`, `sm` and `lsm`. At least one of `l` and `s` is needed: with
neither, nothing informs `Y`, so there is no preset for `m` alone. The default is `debug-ls`, except
for `pixi run test`, whose default is `debug-lsm` so the mass spec code is tested too.
`cmake --list-presets` lists them all.

```bash
pixi run build debug-l          # debug, LOTUS only
pixi run build debug-lsm        # debug, all three
pixi run run release-lsm -- --out results/acol --numThreads all
```

Each preset gets its own build directory, `build/<preset>` (e.g. `build/release-ls`), so switching
back and forth does not trigger a rebuild, and the binary is `build/<preset>/acol`.

### Choosing the storage

Which storage backs the field, and which backs the node state, are two aliases in
`src/storages/storage_backend.h`. The two are chosen independently, and changing one is an edit to
one line. The build system takes no part.

| storage | field             | node state        |
| ------- | ----------------- | ----------------- |
| sparse  | `TStorageYSparse` | `TStorageZSparse` |
| dense   | `TStorageYDense`  | `TStorageZDense`  |

A sparse storage holds its cells in a hash map keyed by the linear index, so its memory tracks the
number of ones rather than the size of the container space. A dense one holds an array over the
whole space. Both hold the same cell, and a cell the storage has no entry for reads as state 0.

A stored cell costs a map node and a bucket slot, which is some tens of bytes where the cell itself
is one or two. Sparse therefore wins on memory well below **one one in twenty cells**, and not
merely below one in two. Choose it on the fill of the container and not on its size.

The interface an alias has to satisfy is the pair of concepts in
`src/storages/storage_concepts.h`, checked with `static_assert` rather than through virtual calls,
so nothing on a storage access path pays for the choice.

#### The posterior field is thinned

A field cell packs its posterior counter into the same 16-bit word as its state, which leaves the
counter 15 bits. A chain of `n` iterations is therefore counted one iteration in
`ceil(n / 32767)`, and that factor also decides which iterations get a trace line. Each run reports
it to its log file.

Both backends hold that cell, so both thin a chain identically. **A dense run before that was true
counted one iteration in `ceil(n / 65535)`**, because the dense counter had a 16th bit of its own.
A dense chain longer than 32767 iterations therefore writes a posterior field at half the previous
resolution, and traces of half the previous length. The numbers a run produces are otherwise
unchanged.

Both defaults are **dense** for now, which is one of the two pairings CI gates.
`docs/adr/0006-each-storage-brings-its-own-traversal.md` argues for a sparse field against a dense
node state, on fill rather than size; that pairing is one line away when the runs need it. The
header records which pairings CI gates.

An external define overrides either alias:

```bash
cmake --preset debug-ls -B build/debug-ls-yfield \
      -DCMAKE_CXX_FLAGS="${CXXFLAGS:-} -DACOL_FIELD_STORAGE=TStorageYDense"
```

That is how `pixi run parity` builds two binaries from one source tree. It gates two of the four
pairings, sparse against sparse and dense against dense. It runs the same simulation and the same
chain under each from a fixed seed, then compares every file they write byte for byte. It runs in
CI on every push. See `tests/backend_parity/`.

Other tasks: `pixi run configure` (configure only), `pixi run clean`, `pixi run distclean`.
`pixi task list` lists them all, and `pixi shell` opens a shell inside the environment.

Every task is a cmake invocation in `pixi.toml`; there is no wrapper script. Which compiler a
build uses is decided in `cmake/toolchain.cmake`, which the presets name, so a plain
`cmake --preset` picks the same one.

### Benchmarking the dense storage

```bash
pixi run bench                                     # synthetic LOTUS-shaped trees at 1/10 scale
pixi run prepare lotus --all --lotus-only          # writes the full LOTUS trees
pixi run bench -- --species inferences/lotus/species.tsv --molecules inferences/lotus/molecules.tsv --threads 32
```

`bench/dense_storage_bench.cpp` runs one chain four times: on `TStorageYDense`/`TStorageZDense`
through the production block update and node-state walks, once with both node states row-major
(`own`) and once laid out as `TTree` lays them out, each tree's cliques contiguous (`own_clique`,
ADR-0013); on `arma::Mat` addressed at the same (row, column); and on `arma::Mat` with every node
state stored clique-contiguous. It prints the time of each pass, the memory each backing takes, and
fails if they did not all end in the same state. `--variants` picks and repeats them. A full-size
run allocates about 19 GiB per backing, one backing at a time.

### Profiling

```bash
pixi run infer profile-lm -- --out run/acol --tree_species ... # writes run/acol_profile.prof
pprof -top    build/profile-lm/acol run/acol_profile.prof
pprof -http=: build/profile-lm/acol run/acol_profile.prof
```

`profile` is a third build mode beside `debug` and `release`: a release build configured with
`ACOL_PROFILING` (the `profile-*` presets), in `build/profile-<sources>`. It links gperftools' CPU
profiler, which the environment ships, and compiles every target with `-g` and frame pointers. The
binary profiles the whole run, from the start of `main` to its end, into `<out>_profile.prof` -- or
`acol_profile.prof` when the command line names no `--out`. gperftools samples on `SIGPROF`, so it
needs no root and works whatever `perf_event_paranoid` says. `CPUPROFILE_FREQUENCY` sets the samples
per CPU-second (default 100), and `CPUPROFILE_REALTIME=1` samples wall-clock time instead. Leave
`CPUPROFILE` unset. See `src/profiling.h`.

pprof ([github.com/google/pprof](https://github.com/google/pprof)) is not in the environment.

### Using cmake directly

The pixi tasks are a convenience wrapper; the presets in `CMakePresets.json` work on their own.
Enter the environment first, since the presets do not do it for you:

```bash
pixi shell
cmake --preset debug-ls
cmake --build --preset debug-ls
```

A preset puts its output in `build/<preset>`; `-B` puts it somewhere else.
`cmake/toolchain.cmake` still chooses the compiler, because `CMakePresets.json` names it.

## Inferring on real data

Three tasks take an **inference scope**, a set of species, to an annotated posterior. No script is
copied or edited.

```bash
pixi run prepare rosaceae --taxon Rosaceae                 # write inferences/rosaceae
pixi run launch rosaceae --tau 0.1 --launch pilot          # run acol on it
pixi run annotate-posterior rosaceae --launch pilot        # add lineages and SMILES
```

`pixi run prepare --help`, `pixi run launch --help` and `pixi run annotate-posterior --help` list
every option.

### Preparing

```bash
pixi run prepare rosaceae --taxon Rosaceae
pixi run prepare roses --taxon "Rosa canina" --taxon Rubus
pixi run prepare roses-by-rank --taxon family:Rosaceae
pixi run prepare lotus --all --lotus-only
```

A taxon of any rank stands for every LOTUS species below it. Repeat `--taxon` for several; `--all`
selects all of LOTUS. A name that LOTUS uses at two ranks is refused. Write it then as `RANK:NAME`,
with one of `domain`, `kingdom`, `phylum`, `class`, `order`, `family`, `tribe`, `genus` or
`species`.

A preparation with mass-spec data needs [`uv`](https://docs.astral.sh/uv/) and the
[`feature-probabilities`](https://github.com/anticipated-chemistry-of-life/feature-probabilities)
repository next to this one. It takes the mzML files of the scope's species, annotates with SIRIUS
those that the annotation database does not hold yet, and writes `ms_data.tsv`.
`--feature-probabilities`, `--metadata` and `--db` replace the directory, the metadata table and the
database. `--filter-by` and `--max-log-ratio` change how `ms_data.tsv` is written: the first sets
the filter labels, and the second caps the log evidence ratio, which has no cap by default.
`--lotus-only` prepares without mass-spec data.

A name in the metadata table matches a species by its genus and species words, also in another
spelling of a hybrid, or as an organism name that LOTUS maps to that species. An organism name
with an infraspecific part, such as a variety, counts as a whole only.

```bash
pixi run prepare rosaceae --taxon Rosaceae --plan          # count and list the files, start no SIRIUS
pixi run prepare rosaceae                                  # finish the unfinished preparation
pixi run prepare rosaceae --db /path/to/database.duckdb    # ... with a database annotated elsewhere
pixi run prepare rosaceae --allow-missing                  # ... without the files that fail
```

`--plan` lists the files of the scope, the files it drops and why, and how many files need
annotating. It writes their names to `files_to_annotate.txt` in the inference directory and stops
there.

The name alone resumes an interrupted or stopped preparation with the recorded options, but for
those that you give. With a scope, the command is a full request: every option that you leave out
takes its default. An unfinished inference may change every option but its scope, so you can plan
first and then add `--max-log-ratio`, `--lotus-only`, `--db` or `--metadata`. A finished inference
refuses every change.

A file that is missing from disk, or that SIRIUS fails on, stops the preparation.
`--allow-missing` finishes without those files and records them in `settings.json`. It is a
permission for one run and is not remembered: give it again when you resume. A file that already
failed with the same database and `feature-probabilities` directory is named and not tried again.
Delete `failed_files.json` in the inference directory to retry it.

`ms_data.tsv` has one row per proposed structure, with its log evidence ratio in the last column,
`log_evidence_ratio`. feature-probabilities fits these values
([ADR-0022](docs/adr/0022-mass-spec-candidates-enter-by-evidence-ratio.md)). An older `ms_data.tsv`
has two log densities instead, and `acol` refuses it. Prepare such an inference again under another
name, or delete its directory first.

The preparation exports the scores of the whole scope at once. `export-scores` refuses a run whose
stored species, ionization mode, instrument type or extraction method differs from the metadata
table, and says how to repair it.

`inferences/<name>/` holds the trees, the paper counts, the LOTUS records, the mass-spec data and
`settings.json`. `settings.json` is written last, so a directory with it is complete.

### Launching

```bash
pixi run launch rosaceae --tau 0.1                         # with mass-spec data
pixi run launch lotus                                      # LOTUS only
pixi run launch rosaceae --tau 0.1 --rho 2 --iterations 5000 --threads 32 --seed 1 --launch rho-2
```

`launch` builds the release preset that the inference needs and runs `acol infer`. `--tau` is
required with mass-spec data and refused without it. `--rho` defaults to 1, which means "as in the
ground truth", and `--iterations` to 10,000. Do not reuse a ρ that was fitted for the former
likelihood ratios. Each launch writes to its own directory,
`inferences/<name>/launches/<launch>/`, and never overwrites one. Without `--launch`, the start
time names it.
[model_validation/README.md](model_validation/README.md#inputs-for-real-data) says how to choose τ
and where the priors come from.

### Convergence diagnostics

Every `acol infer` run writes `<prefix>_diagnostics.tsv`, with a report after each burn-in round and
after each tenth of the sampling iterations. A report has one row per **monitored quantity**: the
scalar parameters that the run updates, the number of ones in the field (`field_ones`) and the
number of leaf pairs in bucket 2 (`leaf_pairs_bucket2`). The log carries the same report.

| Column | Meaning |
| --- | --- |
| `phase` | `burnin` or `sampling` |
| `burnin_round` | the burn-in round, counted from 1; `NA` in a sampling report |
| `iterations` | the number of iterations that the report covers |
| `quantity` | the name of the monitored quantity |
| `mean`, `sd` | over those iterations |
| `split_rhat` | split R-hat |
| `effective_sample_size` | effective sample size |
| `move_rate` | move rate; `NA` for the two field quantities |
| `flags` | the flags, separated by commas; `none` without a flag, `held` for a field quantity that the run holds |

A burn-in report covers its own round only. A sampling report covers every iteration since the
burn-in. A value that cannot be computed is `NA`. The file holds no timing, so identical chains
write identical files. `simulate` does not write it.

The three diagnostics judge how one quantity moves within one chain:

- **Split R-hat** compares the first half of the stretch with the second half. It works on the ranks
  of the values, so an extreme start cannot hide a trend. 1 means that the halves agree. It is `inf`
  if the halves differ and neither half varies.
- **Effective sample size** is the number of independent draws that the correlated values are worth.
  It uses the estimator of the mixing analysis in `model_validation` (Geyer's initial monotone
  sequence).
- **Move rate** is the fraction of the iterations at which a scalar parameter changed its value. It
  is not the acceptance rate of a proposal.

| Flag | In the log | Rule | When |
| --- | --- | --- | --- |
| `barely_moving` | Barely moving | move rate below 5% | always; split R-hat and effective sample size are then `NA` and raise no flag |
| `still_drifting` | Still drifting | split R-hat above 1.05 | always |
| `too_few_draws` | Too few draws | effective sample size below 100 | sampling only |

A stretch of fewer than four values, or a constant one, has no split R-hat and no effective sample
size. `--Y.update false` holds `field_ones`, and `--Z.update false` holds `leaf_pairs_bucket2`. A
held quantity is not flagged.

A report without a flag says "No sign of non-convergence in the monitored quantities". This is not a
proof of convergence: one chain can only show that it has not converged. The diagnostics also say
nothing direct about the posterior of a single cell of the field.

### Notifications

A chain can report to [ntfy](https://ntfy.sh), which you follow in its Android app or web app. Set
the topic once and subscribe to it once:

```bash
export ACOL_NTFY_TOPIC=acol-7f3kq9w2m5xd
pixi run launch rosaceae --tau 0.1 --launch tau-0.1
```

Without a topic, a run sends nothing. **Anyone who knows the topic can read the messages** on the
public server, so choose a name that is hard to guess. A topic is 1 to 64 letters, digits, `-` or
`_`. It also appears in `launch.json`, in `acol.parameters` and in the log of the run, so do not
commit those files.

Each title starts with the run name, `rosaceae / tau-0.1` for the launch above. The messages are:

| Message | When | Priority | Notification |
| --- | --- | --- | --- |
| Started | before the first iteration | default | its own |
| Routine report | each burn-in round but the last; each tenth of sampling but the last | low | one per run, updated in place |
| Burn-in finished | after the last round, in place of that round's report | default; high if anything is flagged | its own |
| Finished | after the output files are written | default; high if anything is flagged | its own |
| Went silent | no report for three report intervals | high | scheduled on the server |

The start message gives the size of the trees, the data, the chain length, the seed and the commit.
Each other message names the flagged quantities first, then the time left, from the speed of the
latest burn-in round or tenth of sampling. The finished message gives the total duration and the
output directory instead. With `--iterations 0`, it says that no sampling iteration was run, and has no
table. Else two tables follow:

- the trend of each monitored quantity over the iterations of the report, with its split R-hat (R̂),
  effective sample size (ESS) and move rate. `–` marks a value that was not computed, and `held` a
  quantity that the run holds.
- its mean and sd.

In the tables, `γ species` is the `gamma` of the species tree, and `μν species` and `vν species`
are its `mean_log_nu` and `var_log_nu`.

The Android app and the web app render the layout and update the routine report in place. The iOS
app shows plain text and separate messages.

If `acol` fails or is killed, for instance by a segmentation fault or for lack of memory,
`launch` sends a high-priority alert, `rosaceae / tau-0.1 · crashed`. It gives the exit status or
the signal, and the last `ERROR:` line at the end of the log, or else its last line, if there is a
log. You stop a launch with Ctrl-C, by closing its terminal or with `kill` on `launch` (SIGHUP,
SIGTERM). `launch` then ends the chain. A launch under `nohup` ignores SIGHUP and runs on. A stopped
launch, a refused launch and a failed build send no message. A SIGHUP or SIGTERM that reaches `acol`
alone counts as a crash. A bare `acol infer` sends no crash alert.

**Went silent** tells you that the machine died or lost its network. ntfy holds it as a scheduled
message. Each routine report and the burn-in finished report schedule it again, three times the
latest report interval ahead, but at least 10 seconds and at most 3 days. ntfy.sh needs a moment to
store a scheduled message, so reports closer than 3 seconds do not all schedule it: a later
iteration schedules the latest one. The chain never waits for this. After the last burn-in
round, the next report is a tenth of sampling. That alert therefore waits three times the longer of
the latest interval and the expected time of that tenth. A run that finishes cancels the alert, and
the crash alert replaces it. Stopping a launch cancels it. A bare `acol infer` that is
stopped or crashes leaves it, so it arrives. There is no alert before the first report. For the same
reason, a cancellation can wait 3 seconds.

A message that does not arrive is logged as a warning, and changes neither the chain nor the exit
status of `launch`. `ACOL_NTFY_SERVER` replaces `https://ntfy.sh` with another server.

A run outside `launch` takes `--ntfy_topic`, and optionally `--ntfy_server`, `--run_name` (default:
the output prefix) and `--run_id` (default: a new one), which keeps the notifications of two runs
apart.

### Annotating the posterior

```bash
pixi run annotate-posterior rosaceae --launch pilot
```

This writes `acol_Y_posterior_annotated.tsv` next to the posterior. It keeps the pairs with a
`fraction_of_one` above 0.8, and adds the species lineage, the SMILES, the NPClassifier ranks and
whether LOTUS already records the pair.
