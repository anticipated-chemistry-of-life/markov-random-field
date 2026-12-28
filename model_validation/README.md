This directory shows a couple of tests to validate the MRF model. See [here](https://anticipated-chemistry-of-life.github.io/acol-dws/notes/ufdb3a64xjinl5jopn58g8q/)

- In the [single root](./single_root) directory, the species tree has a single root and only leaves that are directly linked to the root.
- In the [balanced tree](./balanced_tree) directory, the species tree has a single root and always two children per node.
- In the [convergence_bigger_tree](./convergence_bigger_tree) directory, the species and the molecules tree are bit more complex. This directory was used to check if the model converges with a bigger tree and if it did, after how many iterations.

## Independent-field validation

`simulate_independent.py` draws a whole scenario from a Python reference
implementation that shares no code with the C++ binary, so a disagreement between
them is a bug in one of the two. **Both trees are active.** Each draws its own
node state in one pass down its nodes — root from the stationary distribution,
then every node given its parent, leaves included — and the field is a noisy AND
of the two leaf blocks. Nothing is neutralised: under
[ADR-0005](../docs/adr/0005-each-tree-owns-its-leaf-level-field.md) the reference
is exact with both trees running, which is precisely what
[ADR-0001](../docs/adr/0001-neutralise-molecules-dimension-for-validation.md)
could not do.

```bash
uv run python simulate_independent.py --seed 42     # writes a scenario directory
cd independent_y_s255_m255_seed42

bash rung1_pin_field_and_states.sh                  # each rung in order
uv run python validate_independent.py . rung1_pin_field_and_states
```

The neutralised rung ADR-0005 keeps as a cheap regression check is **not** here.
It needs a neutralised *scenario*, because a neutralised inference against a
scenario both trees drew is a misspecified fit rather than a regression check.
Issue #44 builds it, along with the rest of the ladder.

Run the rungs in order and stop at the first failure. Each pins strictly less
than the one before, so a failure localises the fault: rung 1 pins the field and
both trees' node states, leaves included, and is close to closed form; rung 2
frees the node states, so the block update draws both tree fields given the
pinned field and each tree walks the nodes above them; rung 3 infers everything
from observations, against the simple error model alone, then LOTUS alone, then
both. What `--Y.update false` and `--Z.update false` hold is ADR-0019's.

`validate_independent.py` reports by default; pass `--gates` to make it exit 1 if
a gated coverage lies outside its binomial band. The gate is absolute, not
relative to rung 1: rung 1 knows every node state, which no later rung can match.
Alpha is gated at every rung. Log ν is gated only at rung 1: once the node states
are inferred, one shared var log ν sets every clique's interval at once, and an
exact posterior falls outside the band on about half of all seeds (#112). Branch
lengths are never gated: once the node states are freed, a calibrated posterior
on seed 42 ranks them at a Spearman of about 0.1-0.2, against rung 1's 0.88 (#110).

`validate_replicates.py` is the log ν check for rungs 2 and 3. It scores one rung
in many scenarios, one per seed, and gates each tree's mean alpha and log ν
coverage in standard errors of the scenarios' own scatter, as `compare_fields.py`
does. A shortfall every scenario shares fails it; one unlucky seed does not. The
rung scripts read `ACOL_THREADS` (default `all`) and skip their build when
`ACOL_NO_BUILD` is set, so several can run side by side:

```bash
for s in $(seq 1 16); do uv run python simulate_independent.py --seed "$s"; done
pixi run build release-s
printf '%s\n' independent_y_s255_m255_seed{1..16} |
    xargs -P 16 -I{} env ACOL_NO_BUILD=1 ACOL_THREADS=4 bash {}/rung2_pin_field.sh
uv run python validate_replicates.py rung2_pin_field \
    independent_y_s255_m255_seed{1..16} --gate 3
```

`validate_replicates.py` has a second mode, the [difference report](#difference-report),
for the scenarios that are misspecified on purpose.

`visualize.py` plots a rung's inference output against the truth. Its filename
options default to what the C++ binary writes for a scenario simulated by that
same binary; an independent scenario names its simulation output differently, so
it passes them. Run it from `model_validation/`:

```bash
uv run python visualize.py independent_y_s255_m255_seed42/rung3_from_data_ls \
    --true-values simulated_parameters.txt \
    --true-branch-lengths simulated_parameters.txt \
    --true-y simulated_Y.txt
```

`simulated_parameters.txt` covers both trees, which is why it also serves as the
pooled `--true-branch-lengths` file — a value without a `{tree}` placeholder is
shared by every tree. It carries no `gamma` or `epsilon`, so those get no panel;
`--true-scalar name=value` supplies a truth that no file holds, where one applies.

Separately, `replicates.sh` runs the C++ simulator under the same parameters and
`compare_fields.py` compares both against the analytic prediction. That tests the
simulators; the rungs test inference. Five statistics: the field's density against
the product of the two adjusted rates, each tree field's per-clique density
against that clique's `alpha`, the rate at which the field reads 1 in each link
bucket against `P_k`, the sibling calibration of the species tree field, and the
six counters the C++ traced against a tally of the same cells.

`--gate N` turns the report into a check: each deviation is scored against the
scatter of the replicates themselves, and the command exits non-zero above `N`
standard errors. The scatter comes from the replicates and not from a binomial
formula, because the cells of one replicate are correlated along the trees.

### The enumerable case

Under [ADR-0005](../docs/adr/0005-each-tree-owns-its-leaf-level-field.md) the
joint sums to one by construction. A chain cannot check that. The sum runs over
every `(Z_s, Z_m, Y)`. So `src/independent/enumeration.py` shrinks both trees
until every configuration can be listed, and the suite asserts the total:

```bash
uv run pytest tests/test_independent.py
```

Both trees stay active, and a test pins that they are. The same enumeration used
to measure how far
[ADR-0002](../docs/adr/0002-the-two-tree-product-is-unnormalised.md)'s constant
moved with the parameters, and it ran by hand. It runs in the suite now.

Read the total for what it is. It reads the two node-state densities, and it
reads whether a variable is scored twice, which is ADR-0002's defect. It is blind
to the shape of the link, to the error probability and to the orientation of a
leaf block. The field rate and the reference draw pin those. The module header
says so at more length.

### The LOTUS+MS scenarios

```bash
uv run python simulate_independent.py --mass_spec dense     # independent_y_s255_m255_seed42_ms_dense
uv run python simulate_independent.py --mass_spec sparse    # independent_y_s255_m255_seed42_ms_sparse
uv run python simulate_independent.py --mass_spec two_filter  # independent_y_s255_m255_seed42_ms_two_filter
```

Each is the scenario above plus simulated mass-spec data, drawn by
`src/independent/mass_spec.py` after everything else, so adding `--mass_spec`
leaves the rest of a seed's scenario unchanged. The story is the model's own
([ADR-0018](../docs/adr/0018-mass-spec-candidates-enter-by-likelihood-ratio.md)),
so a recovery failure points at the code and not at misspecification.

- **Layouts.** `dense`: two runs per species leaf. `sparse`: eight species, chosen
  at random, with one run each. Each run of these two has its own extract, and every
  run has the one filter `positive`. `two_filter`: [below](#two-filters). All use
  255-node trees.
- **Detection.** A present molecule is detected in a run with the filter probability
  of the run's filter, an absent one with κ = 0.01. Filter probabilities are drawn
  from the Beta(a, b) prior on the byte grid, a bin centre `(i + 0.5) / 255` for `i` in 0..254
  (never 0 or 1), independently per (filter, molecule leaf). Bin `i` has the mass
  `F((i + 1) / 255) − F(i / 255)` of the Beta(a, b) distribution function `F`. `(a, b)` is
  `--filter_proba_prior_parameters a,b` (finite, > 0, default `0.5,0.5` as in acol), and the
  rung scripts pass the same pair to acol, so the truth is a draw from the model's prior.
  Each detected molecule produces exactly one feature.
- **Unknown features.** Each run also gets Poisson(λ) unknown features. λ is the
  expected number of molecule features per run under the true Y, filter
  probabilities and κ, so about half of all features are unknown (without an
  [outside pool](#outside-structures)). ρ = λ / the number of molecule leaves, or
  over the leaves and the outside pool together when there is one.
- **Candidates.** n_f ~ Uniform{1..20} for both kinds of feature. A molecule
  feature lists its true molecule plus other molecule leaves; an unknown feature
  lists molecule leaves only. Both draw uniformly without replacement, so without
  an [outside pool](#outside-structures) every proposed structure is a molecule leaf.
- **Scores.** A wrong row scores x ~ Uniform(0,1), a true row x ~ Beta(5,1). The
  log correct density is ln 5 + 4 ln x and the log incorrect density is 0.
  These are the defaults of `MassSpecOptions` (`ScenarioConfig.ms_options`):
  `max_candidates`, `correct_shape`, `incorrect_shape`, `log_incorrect_density`.
  A non-flat incorrect density is [below](#incorrect-density-scenarios).
- **Written value.** The column `log_evidence_ratio` holds the log correct density minus the
  log incorrect density, the log likelihood ratio (LR below). It takes the place of the
  evidence ratio in the model's weights, but it holds no odds of the unknown molecule. The ρ
  of a scenario is therefore not 1, the value for real data
  ([ADR-0022](../docs/adr/0022-mass-spec-candidates-enter-by-evidence-ratio.md)).

Truth files, all under the `simulated_` prefix that picks the stattools reader:

| File | Holds |
| --- | --- |
| `simulated_ms_data.tsv` | The data, in the loader's seven columns: `species extract run filter feature molecule log_evidence_ratio`. A run is keyed by (species, run). The only mass-spec file an inference run reads. |
| `simulated_ms_assignment.tsv` | The true assignment, in the layout of the C++ assignment posterior: `species extract run feature molecule fraction`, one row per candidate and one for `<unlisted>`, fraction 1 on the true explanation and 0 elsewhere. A feature with no molecule has its 1 on `<unlisted>`, and so does a feature whose true structure [Top-k](#top-k-scenario) left unlisted. |
| `simulated_parameters.txt` | Also `filter_proba_<filter>_<molecule leaf>`, named as the trace names it (the byte index the C++ stores; the probability is `(index + 0.5) / 255`), `contamination_proba` (κ), `ms_lambda` (λ) and `ms_unknown_rate` (ρ). With an outside pool, also `ms_outside_pool`, `ms_outside_detection` and `ms_outside_rate`, [below](#outside-structures). |

The mass-spec truth is not added to `truth_<tree>.txt`, which `validate_independent.py`
reads its tree scores from, and `meta.json` gains a `mass_spec` entry with the counts.

The rungs are the same three, on the `lm` build, named
`rung1_pin_field_and_states`, `rung2_pin_field` and `rung3_from_data_lm`. Every one
passes `--ms_data`, `--ms_unknown_rate` and `--ms_outside_rate` at their true values
(τ is 0 when the pool is empty), plus `--write_assignment_posterior`. Assignments,
filter probabilities and κ are pinned in none of them, and ρ and τ are the only
mass-spec truth a run is told. `validate_independent.py` still scores alpha, log nu
and the branch lengths on them.

#### Two filters

```bash
uv run python simulate_independent.py --mass_spec two_filter   # ..._ms_two_filter
```

The multi-filter path end to end, against a known truth. The layout is `dense` with its two
runs per species leaf split by filter:

- **Runs.** Every species leaf has one run under `negative` (`run_1`) and one under
  `positive` (`run_2`). The two are acquisitions of the species' one extract,
  `extract_1`, so two runs of one extract stay two runs.
- **Truth.** A filter probability per (filter, molecule leaf), each drawn from the Beta prior on the byte grid
  on its own. `simulated_parameters.txt` names them `filter_proba_negative_<leaf>` and
  `filter_proba_positive_<leaf>`, as the trace does. A run detects a present molecule with
  its own filter's probability. λ is the mean over runs, so over both filters, of the
  expected molecule features per run.
- **Name.** The glob of the dense family, `..._ms_dense`, does not match
  `..._ms_two_filter`.

The rungs are the LOTUS+MS ones. The validator scores each filter's probabilities on their
own: the [mass-spec scores](#mass-spec-scores) stratify the coverage by filter before the
runs present.

#### Outside structures

```bash
uv run python simulate_independent.py --mass_spec dense --outside_pool 512   # ..._ms_dense_outside
uv run python simulate_independent.py --mass_spec sparse --outside_pool 512  # ..._ms_sparse_outside
```

The scenario's pool is 4 times the 128 molecule leaves. `--outside_pool` defaults to 0, and
with 0 every file of the scenario is byte-identical to what it was before the option
existed. With a pool, the scenario name gains the suffix `_outside`. The glob of the
well-specified family, `..._ms_dense`, does not match it, so the replicate tools find each
family by its own pattern.

- **Outside molecules.** The pool holds `outside_0 … outside_<P-1>`, which are no node of
  the molecule tree. In each run, each outside molecule is detected with probability p_o,
  and each detection makes one feature that lists it, with a score from the correct
  density, as a molecule feature lists its molecule. p_o is set to 2λ / P, so a run has
  about twice as many outside features as molecule features. The simulator stops if that
  p_o is 1 or more.
- **Decoys.** Every decoy row of every feature is drawn uniformly, without replacement, from
  the molecule leaves and the pool together. The share of decoy rows that are outside
  structures is P / (P + M), 80% at 4 times.
- **Unknown features.** As before: Poisson(λ) per run, listing decoys only. The outside
  features and the unknown features together are what the unknown molecule explains.
- **Truth.** The true assignment names the outside molecule on an outside feature, so it has
  fraction 1 on a row that is no molecule leaf. `simulated_parameters.txt` also holds
  `ms_outside_pool` (P), `ms_outside_detection` (p_o) and `ms_outside_rate` (τ), and its
  `ms_unknown_rate` is the ρ below.
- **Contrast rung.** `rung3_from_data_lm_tau0.sh` is rung 3 under rung 3's seed with
  `--ms_outside_rate 0`, the model of ADR-0018. Only a scenario with a pool gets it. Score it
  with `validate_independent.py` like any rung, and set it against rung 3 with the
  [difference report](#difference-report), `--baseline-rung rung3_from_data_lm`.

**The ρ and the τ at which the model is exact.** Let N = M + P be the number of structures
a decoy can be, and let a feature of n rows be a set of n structures. In the process, n is
drawn without regard to the source of the feature. A feature of a source, a leaf or an
outside molecule, lists it and n − 1 decoys drawn from the other N − 1 structures, so one
list has probability P(n) / C(N−1, n−1). An unknown feature lists n decoys drawn from N, so
its list has probability P(n) / C(N, n). Scores multiply in g₁ for the source row and g₀ for
every other row. The ratio of the two list probabilities is

C(N, n) / C(N−1, n−1) = N / n,

the same for a leaf as for an outside molecule. On the prior side, a leaf m has the odds
q_m / (1 − q_m) of having a feature (ADR-0018), an outside molecule the odds
p_o / (1 − p_o), and the Poisson(λ) unknown features give each unknown feature the weight λ.
Multiply every explanation of a feature by n / N, and the weights are

- a leaf m: q_m / (1 − q_m) · LR_m, as the model has them;
- an outside structure j: p_o / (1 − p_o) · LR_j;
- the unknown molecule with no outside structure: (λ / N) · n.

The model's unknown weight is ρ n_f + τ Σ LR_j. So

**ρ = λ / (M + P) and τ = p_o / (1 − p_o).**

τ has the expected form. ρ is not λ / M: decoys now come from M + P structures, so a given
structure is on an unknown feature's list with probability n / (M + P). With no pool,
ρ = λ / M as before. These are the values the simulator writes.

The model is exact at these values except in one place, which ADR-0020 accepts. In the
process an outside molecule has at most one feature in a run. The model keeps the rule for
leaves and exempts the unknown molecule from it, so two features of a run can both take the
same outside structure. A second feature lists a given outside molecule as a decoy with
probability n / (M + P), but it scores high on it only when the molecule is that feature's
own, so the weight the model gives to the double use should be small. The gates measure it.

#### Incorrect density scenarios

```bash
uv run python simulate_independent.py --mass_spec dense --g0_draw_shape 1     # ..._ms_dense_g0beta13
uv run python simulate_independent.py --mass_spec dense --g0_draw_shape 1.5   # ..._ms_dense_g0sweep_a1.5
```

With `--g0_draw_shape a`, every wrong row scores x ~ Beta(a, 3), and the g0 of the written
ratio is the Beta(1, 3) density, with the log ln 3 + 2 ln(1 − x), at each row's score, whatever
a is. True rows, lists and every other draw are those of the flat scenario of the same seed:
a wrong score is the Beta(a, 3) inverse CDF at the same uniform draw, so the families of one
seed differ in the wrong scores alone. Without the option the density is flat, as before.

- **Correct non-flat g0, a = 1, suffix `_g0beta13`.** The written g0 is the density the wrong
  scores are drawn from. ρ and τ are derived above for any g₀ that is the true density of
  wrong scores, so the model is exact here and the scenario is gated like the flat one.
- **Distortion sweep, a ∈ {1.25, 1.5, 2}, suffix `_g0sweep_a<a>`.** Beta(a, 3) puts more mass
  on high scores than the written Beta(1, 3) does, so a decoy's likelihood ratio is too large
  where it scores high. This is the direction that puts false presence into the field. The
  sweep has no gate: the [difference report](#difference-report) prints its scores against
  the `_g0beta13` family of the same seeds and layout.

`meta.json` records a under `mass_spec.g0_draw_shape`.

#### Top-k scenario

```bash
uv run python simulate_independent.py --mass_spec dense --outside_pool 512 --top_k 200   # ..._ms_dense_outside_topk200
```

SIRIUS keeps only the Top-k proposed structures of a feature (k = 200), which cuts 14.1% of
the real features, and a calibration can only be fitted on the rows it is given. With
`--top_k k` the simulator does both, with fitted densities. The option needs `--outside_pool`,
so that a pool can be larger than the molecule leaves, and it does not combine with
`--g0_draw_shape`. The scenario name gains `_topk<k>` after `_outside`, so the glob of the
outside family, `..._outside`, does not match it.

- **Pools.** Each feature draws a pool of N_f structures in place of its n_f ~ Uniform{1..20}
  list: a source and N_f − 1 decoys, or N_f decoys for an unknown feature, uniformly from the
  leaves and the outside pool as before. N_f is log-normal with median 40, rounded and clipped
  to [1, M + P]. The sd of ln N_f is ln(k / 40) / Φ⁻¹(0.85), 1.55 at k = 200, so that
  P(N_f > k) is 15%. At M + P = 640 the clip touches 3.7% of the pools, all of them above k,
  so it does not move the cut share.
- **Lists.** A feature lists the top min(N_f, k) of its pool by score. The data file holds
  the listed rows only, so the n_f of ρ·n_f is the listed count.
- **Truth below k.** A true structure that ranks below k is not listed. Its molecule still
  counts as detected: the feature stays in the data with its k listed decoys, and the true
  assignment puts its 1 on `<unlisted>`. With Beta(5, 1) true scores this is rare.
  `meta.json` counts these features under `mass_spec.n_truths_below_k`, and the cut ones
  under `mass_spec.n_cut_features`.
- **Densities.** The g1 and g0 of the written ratio are histograms with 20 equal bins on [0, 1]:
  g1 of the listed true rows of a calibration set, and g0 of its listed wrong rows. An empty
  bin gets the density 10⁻³, so every written log ratio is finite. The calibration set is
  10,000 features, each of a true structure drawn uniformly from the M + P structures, with
  the same pools, k and score draws as the scenario: ground-truth features, as
  feature-probabilities' are. It draws from its own stream, `SeedSequence(seed).spawn(1)[0]`,
  so the scenario's draws do not depend on it. The cut keeps the high decoys, so the fitted
  g0 rises with the score although every decoy is drawn flat.
- **ρ and τ.** The rung scripts pass the values of the outside family, λ / (M + P) and
  p_o / (1 − p_o). The [derivation](#outside-structures) does not hold here: a cut list
  depends on the scores, and the densities are fit on cut lists. The scenario is
  misspecified on purpose, so it has no gate. The [difference report](#difference-report)
  sets it against the `_outside` family of the same seeds and layout. It gets the τ = 0
  contrast rung, as every scenario with a pool does, but the report does not use it.

`meta.json` records k, the pool median, the sd of ln N_f and the two ablation switches under
`mass_spec`.

Two ablations separate the three changes of the scenario. Each keeps every draw of
`_topk<k>`, so a difference report against it isolates one change:

- `--topk_true_densities` (suffix `_truedens`) takes the densities the scores are drawn
  from, Beta(5, 1) and flat, in place of the fitted histograms. It fits no calibration set.
- `--topk_no_cut` (suffix `_nocut`) lists the whole pool. With `--topk_true_densities`,
  `..._topk200_nocut_truedens` changes only the list lengths against `_outside`.

#### Mass-spec scores

On a LOTUS+MS scenario `validate_independent.py` adds a `-- mass spec --` block,
scored by `src/independent/recovery.py` from `simulated_Y.txt`, `simulated_lotus.tsv`,
`simulated_ms_assignment.tsv`, `simulated_parameters.txt` and the rung's `acol_Y_posterior.tsv`,
`acol_assignment_posterior.txt` and `acol_trace.txt`:

- **Field.** AUC of P(Y=1) against the true Y, and a reliability table (ten equal bins:
  mean predicted, observed frequency, count), each for species with runs and species
  without. A cell the posterior file omits was never a one and counts as 0. Reported,
  no threshold.
- **Field false presence.** The mean P(Y=1) over the cells whose truth is 0, that have no
  LOTUS record, and that lie in species with at least one run. In a LOTUS+MS run only a
  run of its species observes such a cell. A rise of the score between two runs is
  therefore false presence that mass spectrometry put into the field. A cell the
  posterior omits counts as 0. The validator writes the score to `validation_summary.json`
  as `field_false_presence`. Reported, no threshold.
- **Assignment.** From `acol_assignment_posterior.txt` against
  `simulated_ms_assignment.tsv`, over every (run, feature). The posterior has a row for
  each proposed structure of a feature and one named `<unlisted>`; it has no `<unknown>`
  row. A proposed structure that is not a molecule leaf is an outside structure, and
  P(unknown) is the sum of the outside structure rows and `<unlisted>`. The scores are
  the accuracy of the posterior mode against the true assignment (a candidate molecule,
  an outside structure, or `<unlisted>`); the mean posterior mass on the true
  assignment, a truth that is an outside structure being scored on its own row; and
  the mean P(unknown), reported separately for features whose truth is the unknown
  molecule (an outside structure or `<unlisted>`) and for features of a detected
  molecule (a good fit is high on the first, low on the second). Reported, no
  threshold. The C++ loads no feature that lists no molecule leaf, and writes no rows for
  it, so the validator leaves such a feature out of the data and the truth before it
  scores (`recovery.loaded_features`). With an outside pool that is a real share of the
  features. Before scoring, the file's format is checked against
  `simulated_ms_data.tsv`: every loaded (run, feature) is present with all its proposed
  structures and `<unlisted>`, nothing else is, every fraction lies in [0, 1] and each
  feature sums to 1. A malformed or incomplete file fails the validation with a
  message naming the feature.
- **Filter probabilities.** 90% credible-interval coverage over the (filter, molecule
  leaf) pairs, stratified by filter and, within it, by the number of runs of that filter
  the molecule is present in (the runs of the filter in species whose true Y carries
  it): `0`, `1`, `2`, `3-9`, `10+`; empty strata are skipped. The validator reads each
  run's filter from `simulated_ms_data.tsv`, and the filter and molecule leaf from the
  parameter name, `filter_proba_<filter>_<molecule leaf>`: a filter label holds no `_`.
  A filter probability of the truth that the trace does not name fails the validation.
  A bias in one filter shows in that filter's strata only.
- **κ.** Whether its 90% interval holds the truth.
- **Pass rule.** A filter-probability stratum, one filter's one range of runs present,
  passes when its coverage lies inside the 95% binomial band around 0.9, the central
  95% of Binomial(n, 0.9) over n. The band is two-sided, so over-wide intervals fail as
  well as over-confident ones. κ is a single interval, and the band at n = 1 is [0, 1],
  which a miss would also pass; κ therefore passes when its interval holds the truth.

Pass and fail are printed and written to `validation_summary.json` under `mass_spec`;
they do not set the exit code. Scenarios without mass spec are scored exactly as before.

#### Difference report

A scenario that is misspecified on purpose has no truth that its run must recover. It gets a
size of bias, not a pass or a fail. `validate_replicates.py` prints that size in its second
mode. The mode takes a scenario family and a baseline family with the same seeds and layout.
For each score it prints the mean over the seeds, the baseline's mean and the difference. It
has no gate, and `--gate` is an error with it.

```bash
# A family at rung 3 against its baseline family.
uv run python validate_replicates.py rung3_from_data_lm \
    independent_y_s255_m255_seed{1..16}_ms_dense_<suffix> \
    --baseline 'independent_y_s255_m255_seed*_ms_dense'

# Rung 2 (the field pinned to the truth) against rung 3 of one family.
uv run python validate_replicates.py rung2_pin_field \
    independent_y_s255_m255_seed{1..16}_ms_dense \
    --baseline-rung rung3_from_data_lm
```

- `--baseline` is a glob for the baseline family's scenario directories. Quote it, so that
  the tool expands it and not the shell. The seed in each scenario's `meta.json` pairs the
  scenario with its baseline. The tool leaves out a match that holds no scenario, and a
  match whose seed is no scenario's seed. A scenario seed with no match is an error. So are
  two matches of one seed, and a match whose layout is not its scenario's.
- `--baseline-rung` is the baseline's rung. It defaults to the rung of the scenarios.
  Without `--baseline`, the baseline is that rung of the same scenarios.
- The scores are: the assignment calibration (the mean posterior on the true assignment, and
  the mean unknown posterior on unknown features), field false presence, the AUC of the field
  for species with runs and for species without, the alpha and log nu coverage of each tree,
  the kappa coverage (1 when its 90% interval holds the truth, so its mean is the share of
  seeds that do), and the filter-probability coverage in each stratum of runs present of
  each filter, labelled `filter probability coverage, <filter>, runs <stratum>`.
- A score that no seed has in both families gets no row. A seed that lacks a score in either
  family drops out of both means of that score, so the two means average the same seeds.
  The `seeds` column counts the seeds that remain.

### Remarks

- **The branch-length budget is conserved.** Bins must sum to
  `n_branches * n_bins / 2`, enforced once at startup and preserved by every
  proposal thereafter, which only ever moves +1 on one branch and -1 on another.
  Branch lengths summing to anything else are _unreachable_, not merely unlikely.
- **Initial-value files are dispatched by filename.** A `name`/`value` file is
  only matched up by parameter name when the filename contains `trace`,
  `simulated`, `meanVar`, `statePosteriors` or `posteriorMode`. Otherwise it must
  be a bare one-column file of exactly the right length. Renaming
  `simulated_parameters.txt` breaks `replicates.sh`.
- **Research effort is driven by log paper counts, not raw ones.** The counts
  are read raw (`read_paper_counts` in `src/lotus/paper_counts.cpp`) and the
  `log(count + 1)` is applied by `lotus_math::TReportingModel`. Simulating LOTUS
  data from raw counts is indistinguishable from an inference bug.
- **`--numThreads all` is not reproducible for `infer`.** Two identical
  invocations under the same `--fixedSeed` give posterior means differing by ~0.2
  posterior standard deviations. The cell draws are hashed from their position
  (ADR-0007); what is left is the alpha and nu moves, which still draw from the
  thread-local generator inside the clique loop. Any test that compares `infer`
  runs exactly must pass `--numThreads 1`. A `simulate` run is reproducible at any
  thread count -- it is a forward draw and takes nothing from the thread-local
  generator -- and `pixi run parity` gates it.
- **"internal nodes" means two different things.** The startup log line counts
  internal nodes _excluding_ roots, while `TPhylogeny::n_internal_nodes()`
  _includes_ them. Neither sizes the node state any more: since ADR-0005 that
  dimension spans every node of its tree, leaves included.

## Inputs for real data

`pixi run prepare` and `pixi run launch` ([README](../README.md#inferring-on-real-data)) run
`acol` on the real data. `prepare` derives the prior on ε from the scope. `launch` takes two
rates: ρ, an input with a default, and τ, a plug-in value from a pilot run.

### The prior on ε

The prior on ε is Beta(4, 4 / mean), with

mean = 0.03 × records ÷ (species leaves × molecule leaves),

and the chain starts at the mean. `prepare` computes it from the counts of the scope and writes
both to `settings.json`, so the prior always fits the data. `launch` passes them as
`--epsilon_prior_parameters` and `--epsilon`. The chain starts at the prior mean because it moves
slowly under this prior from the `acol` default start, 0.001. For Rosaceae the mean is
2.95·10⁻⁶ and β is 1.36·10⁶.

The 0.03 comes from the LOTUS manual check (Rutz et al. 2022, eLife 11:e70780): 97 of 100
checked records were true, so the false share has the posterior Beta(4, 98) under a uniform
prior. Its mode is 3 / 100. That share of the records, spread over every cell of the field, is
the mean. The prior takes only the shape 4 from Beta(4, 98) and sets β so that its mean is this
mode-derived value; a mean taken from the mean of Beta(4, 98) would be higher by about a third.
The value is a lower bound on ε: the check asks whether the cited paper reports the pair, not
whether the paper is right.

A 128 × 128 scenario at ε ≈ 3·10⁻⁶ has on average 16,384 × 3·10⁻⁶ ≈ 0.05 false records, so
almost every such scenario has none. A scenario at the real ε therefore tests only the
prior: the data hold nothing for the posterior on ε to recover.

### The outside rate τ

No data set measures τ ([ADR-0020](../docs/adr/0020-outside-structures-enter-the-unknown-weight-by-likelihood-ratio.md)),
so it has no default, and `launch` refuses mass-spec data without `--tau`. Set it by plug-in:

1. Run a pilot at τ = 0.1: `pixi run launch NAME --tau 0.1 --launch pilot`.
2. For each in-tree candidate of each feature, a molecule leaf m listed for a feature of a
   run of species s, take its detection odds from the pilot's posterior means: q_m / (1 − q_m),
   with q_m the filter probability of m, if Y_sm = 1 and κ / (1 − κ) if Y_sm = 0, weighted by
   P(Y_sm = 1).
3. Set τ to the mean of these odds over all in-tree candidates, and run at that τ:
   `pixi run launch NAME --tau TAU --launch final`.
4. Check the result against launches at τ ∈ {0.01, 0.1, 1}; the pilot is the one at 0.1:
   `pixi run launch NAME --tau 0.01 --launch tau-0.01` and
   `pixi run launch NAME --tau 1 --launch tau-1`. A field or assignment posterior that moves
   much across these values is set by τ, not by the data.

τ keeps its meaning with evidence ratios, but a value tuned with the former likelihood ratios
must be checked again.

### The unknown rate ρ

ρ is the unknown molecule's weight per structure proposed for a feature
([ADR-0022](../docs/adr/0022-mass-spec-candidates-enter-by-evidence-ratio.md)). It is an
input, not an estimate. `launch` defaults to 1, and `--rho` changes it. The evidence ratios
already hold the odds of the unknown molecule in the ground truth of feature-probabilities, so
ρ is a correction to those odds, and 1 means "as in the ground truth". A value fitted for the
former likelihood ratios, 1.4 or 1.314, would count those odds twice. 1 is a lower bound for
field data: a library compound is more likely to be listed than a field molecule.

## The mixing cost of dropping the block update

ADR-0005 argued for the leaf layer's eight-state block update on the grounds
that the field and both tree fields are metastable under single-variable draws at
a small error probability, and that the failure would present as slow mixing
rather than as a bug. Issue #68 deleted that block update. `mixing_cost/`
measures what that costs, since slow mixing is not something a test suite trips
over.

```bash
bash mixing_cost/run.sh
```

Two binaries — the revision before the block update was deleted, and the working
tree — infer from one data set the reference binary simulated. The data set is
fixed and the seed is not: the pattern of random-number consumption changed, so
the two cannot be compared seed for seed.
`compare_mixing.py` reads the joint density trace's autocorrelation time and both
tree field posteriors, the second as a point on the ADR-0005 ridge.
[`mixing_cost/README.md`](./mixing_cost/README.md) says how, and
[`mixing_cost/findings.md`](./mixing_cost/findings.md) is the recorded result.
