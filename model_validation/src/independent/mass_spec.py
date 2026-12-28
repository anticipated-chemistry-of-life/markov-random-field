"""The LOTUS+MS scenarios' mass-spec half: runs, features, candidates and scores.

The generative story follows the C++ model's detection table and ADR-0018, and
shares no code with the C++:

* a present molecule is detected in a run with the filter probability of the run's
  filter, an absent one with the contamination probability kappa;
* each detected molecule produces exactly one feature;
* each run also gets Poisson(lambda) *unknown* features, lambda being the expected
  number of molecule features per run under the true field, filter probabilities
  and kappa. So about half of all features are unknown, as on real data, unless there is an
  outside pool, which adds outside features;
* every feature proposes n_f ~ Uniform{1..20} structures by default, the same distribution
  for both kinds, so the list length carries no evidence and the unknown weight
  rho * n_f is exact. A molecule feature lists its true molecule plus decoys, an unknown
  feature decoys only; both draw uniformly without replacement. Decoys are molecule
  leaves, and with an outside pool (`MassSpecOptions.outside_pool`, ADR-0020) the pool's
  outside molecules too. Each outside molecule is detected in a run with probability p_o
  and each detection makes one feature that lists it;
* by default a wrong row scores x ~ Uniform(0,1) and a true row x ~ Beta(5,1), so the log
  correct density is ln 5 + 4 ln x and the log incorrect density is 0. All of these draw
  settings are the fields of `MassSpecOptions`. With `g0_draw_shape` a, a wrong row scores
  Beta(a, 3) and the log incorrect density is taken as Beta(1, 3)'s: correct at a = 1,
  too low on high scores at a > 1;
* with `top_k` k (SIRIUS-style Top-k), a feature draws a pool of N_f structures, N_f
  log-normal, and lists only the top min(N_f, k) of its pool by score. A true structure that
  ranks below k is not listed, but its molecule still counts as detected. The log densities
  are then histograms fit on the listed rows of a separate calibration set.

The data file holds one value per row, the log correct density minus the log incorrect density,
in the column `log_evidence_ratio`. It is a likelihood ratio, which takes the evidence ratio's
place in the model's weights. It holds no odds of the unknown molecule, so rho is not 1 here
(ADR-0022).

rho = lambda / N, N being the number of molecule leaves plus the pool, and tau = p_o / (1 - p_o):
a consequence of the story, not a choice (the README derives them). Top-k breaks the
derivation, and the scenario keeps these values. The inference run is given rho and tau and
nothing else of this module's truth.
"""

from __future__ import annotations

import math
import pathlib
from dataclasses import dataclass
from statistics import NormalDist

import numpy as np
import pandas as pd
from scipy.special import betainc, betaincinv

from .indexing import TreeIndex

DATA_FILE = "simulated_ms_data.tsv"
ASSIGNMENT_FILE = "simulated_ms_assignment.tsv"

UNLISTED = "<unlisted>"
"""The reserved name the C++ writes the rest of the unknown molecule's fraction under, after
each outside structure has its share. The true assignment puts a feature with no
molecule there."""

OUTSIDE_PREFIX = "outside_"
"""The name of an outside molecule is this prefix and its number in the pool."""

CONTAMINATION = 0.01
OUTSIDE_FEATURE_RATIO = 2.0
"""Outside features per molecule feature, near the real export's ratio."""
N_FILTER_LEVELS = 255
"""Filter probabilities live on the byte grid `(i + 0.5) / 255`, `i` in `0..254`, the
bin centres: the C++ caps the index at 254 (`MAX_FILTER_PROBABILITY_INDEX`), and the
grid holds neither 0 nor 1."""


def filter_probability(index):
    """The filter probability of a filter index: the bin centre `(index + 0.5) / 255`.
    `index` is an int or an integer array."""
    return (index + 0.5) / N_FILTER_LEVELS


FILTER_PROBA_PRIOR_PARAMETERS = (0.5, 0.5)
"""The Beta(a, b) prior of a filter probability: acol's default of `--filter_proba_prior_parameters`
(`src/cli.h`), U-shaped. The simulator draws the filter indices from it and passes it to acol."""


def parse_filter_prior(text: str) -> tuple[float, float]:
    """`'a,b'` as `--filter_proba_prior_parameters` takes it. Raises `ValueError` unless both
    are numbers, finite and > 0."""
    parts = text.split(",")
    try:
        if len(parts) != 2:
            raise ValueError
        a, b = float(parts[0]), float(parts[1])
    except ValueError:
        raise ValueError(
            f"filter_proba_prior_parameters are 'a,b', two numbers, not {text!r}."
        ) from None
    return validated_filter_prior((a, b))


def validated_filter_prior(prior: tuple[float, float]) -> tuple[float, float]:
    a, b = prior
    if not (math.isfinite(a) and math.isfinite(b) and a > 0.0 and b > 0.0):
        raise ValueError(
            f"filter_proba_prior_parameters must be finite and > 0, not {a},{b}."
        )
    return a, b


def filter_bin_masses(a: float, b: float) -> np.ndarray:
    """The Beta(a, b) mass of each of the `N_FILTER_LEVELS` bins `(i/255, (i+1)/255]`.
    The upper half comes from the mirrored function, so tail bins keep their mass.
    See ADR-0021, "Tail numerics"."""
    edges = np.arange(N_FILTER_LEVELS + 1) / N_FILTER_LEVELS
    lower = np.diff(betainc(a, b, edges[: N_FILTER_LEVELS // 2 + 2]))
    mirrored = -np.diff(betainc(b, a, 1.0 - edges[N_FILTER_LEVELS // 2 + 1 :]))
    # Bins 0..127 end at or below edge 128, bins 128..254 start at or above it.
    return np.concatenate([lower[: N_FILTER_LEVELS // 2 + 1], mirrored])


FILTER = "positive"
"""The filter label of every run of a single-filter layout. The trace names its filter
probabilities `filter_proba_<filter>_<molecule leaf>`."""


@dataclass(frozen=True)
class MassSpecOptions:
    """The draw settings of the mass-spec half, with the values the scenarios use by default."""

    max_candidates: int = 20
    """A feature proposes `n_f ~ Uniform{1..max_candidates}` structures."""
    correct_shape: float = 5.0
    """A true row scores Beta(correct_shape, 1): its density is `correct_shape x^(correct_shape - 1)`,
    and the log correct density of every row is that density's log at its score."""
    incorrect_shape: float = 1.0
    """A wrong row scores Beta(incorrect_shape, 1); 1 is Uniform(0, 1)."""
    log_incorrect_density: float = 0.0
    """The log incorrect density of every row. 0 is a flat density."""
    outside_pool: int = 0
    """The number of outside molecules (ADR-0020): molecules with no leaf in the tree, that
    a feature can list. 0 is no outside structure at all, and leaves every draw as it was."""
    g0_draw_shape: float | None = None
    """`a`: a wrong row scores Beta(a, 3), and the log incorrect density is the
    Beta(1, 3) log density at each row's score, whatever `a` is. 1 is a correct non-flat
    incorrect density. Above 1, decoys score higher than that density says. `None`
    leaves `incorrect_shape` and `log_incorrect_density` in charge."""
    top_k: int | None = None
    """k: a feature draws a pool of N_f structures and lists the top min(N_f, k) of it by
    score. N_f is log-normal with median `pool_median` and the spread that cuts `cut_share`
    of the features, clipped to 1 and to the number of structures. The log densities
    are histograms fit on the listed rows of a calibration set. Needs the outside pool, so
    that a pool can be larger than the molecule leaves. `None` lists every proposed structure,
    and n_f ~ Uniform{1..max_candidates}."""
    pool_median: float = 40.0
    """The median of the log-normal N_f under `top_k`."""
    cut_share: float = 0.15
    """The share of features whose pool is longer than k, near the real export's 14.1%."""
    calibration_features: int = 10_000
    """The features of the calibration set the densities are fit on, under `top_k`."""
    topk_cut: bool = True
    """Ablation, under `top_k`: `False` lists the whole pool, so only the pool sizes change.
    The draws stay those of the cut scenario."""
    fit_densities: bool = True
    """Ablation, under `top_k`: `False` takes the densities the scores are drawn from, as
    without Top-k, and fits no calibration set. The draws stay those of the fitted scenario."""

    filter_proba_prior_parameters: tuple[float, float] = FILTER_PROBA_PRIOR_PARAMETERS
    """`(a, b)`: a filter index is drawn from the Beta(a, b) bin masses, the prior acol is told
    with `--filter_proba_prior_parameters a,b`, so the truth is a draw from the model's prior."""

    def __post_init__(self) -> None:
        validated_filter_prior(self.filter_proba_prior_parameters)
        if self.g0_draw_shape is not None:
            if not (math.isfinite(self.g0_draw_shape) and self.g0_draw_shape >= 1.0):
                raise ValueError(
                    f"g0_draw_shape must be finite and >= 1, not {self.g0_draw_shape}: below 1 "
                    "decoys would score lower than the Beta(1, 3) of the written ratio says."
                )
            if self.incorrect_shape != 1.0 or self.log_incorrect_density != 0.0:
                raise ValueError(
                    "g0_draw_shape sets the incorrect density, so incorrect_shape and "
                    "log_incorrect_density must keep their defaults."
                )
        if self.top_k is None:
            if not (self.topk_cut and self.fit_densities):
                raise ValueError("topk_cut and fit_densities are ablations of top_k.")
            return
        if self.outside_pool <= 0:
            raise ValueError(
                "top_k needs an outside pool, so that a pool can be larger than the leaves."
            )
        if not self.top_k > self.pool_median > 0.0:
            raise ValueError(
                f"top_k ({self.top_k}) must be above the pool median ({self.pool_median}), "
                "which must be positive, or no spread cuts the share."
            )
        if not 0.0 < self.cut_share < 0.5:
            raise ValueError(f"cut_share must lie in (0, 0.5), not {self.cut_share}.")
        if self.calibration_features < 1:
            raise ValueError("The calibration set needs at least one feature.")
        if (
            self.g0_draw_shape is not None
            or self.log_incorrect_density != 0.0
            or self.max_candidates != 20
        ):
            raise ValueError(
                "top_k draws the pool sizes and fits the densities, so g0_draw_shape, "
                "log_incorrect_density and max_candidates must keep their defaults."
            )

    @property
    def pool_spread(self) -> float:
        """The sd of ln N_f under `top_k`: the one at which P(N_f > k) is `cut_share`."""
        assert self.top_k is not None
        z = NormalDist().inv_cdf(1.0 - self.cut_share)
        return math.log(self.top_k / self.pool_median) / z


G0_SHAPE_B = 3.0
"""The second shape parameter, b, of the Beta(a, 3) wrong-score draw and of the Beta(1, 3)
that the written ratio divides by."""


def written_log_g0(x: np.ndarray) -> np.ndarray:
    """The Beta(1, 3) log density, ln 3 + 2 ln(1 - x): the incorrect density that the written
    ratio of a scenario with `g0_draw_shape` divides by."""
    return np.log(G0_SHAPE_B) + (G0_SHAPE_B - 1.0) * np.log1p(-x)


DENSITY_BINS = 20
"""The fixed number of equal bins on [0, 1] of a fitted density histogram."""
DENSITY_FLOOR = 1e-3
"""The density an empty bin of a fitted histogram gets, so every written log ratio is
finite."""


@dataclass(frozen=True)
class Calibration:
    """The listed rows of the calibration set: features drawn like the scenario's, each of
    a true structure, as feature-probabilities' ground-truth features are."""

    scores: np.ndarray
    """The score of every listed row."""
    is_true: np.ndarray
    """Whether each listed row is its feature's true structure."""
    list_lengths: np.ndarray
    """The listed rows of each feature."""
    pool_sizes: np.ndarray
    """N_f of each feature, before the cut."""


def _density_bin(x: np.ndarray) -> np.ndarray:
    """The bin of each score in [0, 1], the last bin closed, as `np.histogram` bins it."""
    edges = np.linspace(0.0, 1.0, DENSITY_BINS + 1)
    return np.clip(np.searchsorted(edges, x, side="right") - 1, 0, DENSITY_BINS - 1)


def _log_histogram(x: np.ndarray) -> np.ndarray:
    """The log density of `x` per bin, with `DENSITY_FLOOR` in an empty bin."""
    counts = np.bincount(_density_bin(x), minlength=DENSITY_BINS)
    density = counts * DENSITY_BINS / max(len(x), 1)
    return np.log(np.where(counts > 0, density, DENSITY_FLOOR))


@dataclass(frozen=True)
class HistogramDensities:
    """The g1 and g0 of the written ratio of a Top-k scenario: histograms of the calibration
    set's listed true rows and listed wrong rows."""

    log_g1: np.ndarray
    log_g0: np.ndarray

    @classmethod
    def fit(cls, calibration: Calibration) -> HistogramDensities:
        return cls(
            log_g1=_log_histogram(calibration.scores[calibration.is_true]),
            log_g0=_log_histogram(calibration.scores[~calibration.is_true]),
        )

    def at(self, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Log g1 and log g0 at each score."""
        bins = _density_bin(x)
        return self.log_g1[bins], self.log_g0[bins]


FILTER_PARAMETER = "filter_proba"


def filter_parameter_name(filter_label: str, leaf: str) -> str:
    """The trace name of the filter probability of `leaf` under `filter_label`."""
    return f"{FILTER_PARAMETER}_{filter_label}_{leaf}"


def split_filter_parameter_name(name: str) -> tuple[str, str] | None:
    """The (filter label, molecule leaf) a filter-probability trace name names, or `None`
    for any other name. A filter label has no `_`. The first `_` after the parameter's own
    name therefore ends it. A molecule leaf may hold `_`."""
    prefix = f"{FILTER_PARAMETER}_"
    if not name.startswith(prefix):
        return None
    filter_label, _, leaf = name[len(prefix) :].partition("_")
    return filter_label, leaf


CONTAMINATION_PARAMETER = "contamination_proba"
LAMBDA_PARAMETER = "ms_lambda"
UNKNOWN_RATE_PARAMETER = "ms_unknown_rate"
OUTSIDE_POOL_PARAMETER = "ms_outside_pool"
OUTSIDE_DETECTION_PARAMETER = "ms_outside_detection"
OUTSIDE_RATE_PARAMETER = "ms_outside_rate"


@dataclass(frozen=True)
class Layout:
    """How many runs there are, for which species, and under which filters."""

    name: str
    runs_per_filter: int
    """The runs of each species with runs, under each filter."""
    n_species_with_runs: int | None
    """`None`: every species leaf has runs."""
    filters: tuple[str, ...] = (FILTER,)
    """The filter labels, in sorted order, as the C++ numbers them."""

    @property
    def runs_per_species(self) -> int:
        return self.runs_per_filter * len(self.filters)


LAYOUTS = {
    "dense": Layout("dense", runs_per_filter=2, n_species_with_runs=None),
    "sparse": Layout("sparse", runs_per_filter=1, n_species_with_runs=8),
    "two_filter": Layout(
        "two_filter",
        runs_per_filter=1,
        n_species_with_runs=None,
        filters=("negative", "positive"),
    ),
}


@dataclass(frozen=True)
class Feature:
    species: int
    """Species leaf number."""
    extract: str
    run: str
    """The run id, unique within the species. The k-th run of every filter is an acquisition
    of the species' k-th extract. Runs of different filters thus share extracts."""
    filter: str
    feature: str
    candidates: np.ndarray
    """Structure numbers of the proposed structures: molecule leaves, then outside molecules.
    Under Top-k, only the listed ones."""
    scores: np.ndarray
    """The score of each proposed structure."""
    log_correct: np.ndarray
    log_incorrect: np.ndarray
    """The two log densities of each row. The data file holds their difference."""
    true_molecule: int | None
    """The structure that made the feature; `None` for an unknown feature. Under Top-k it can
    be missing from `candidates`, and it still counts as detected."""
    true_score: float | None
    """The score of the true structure, listed or not; `None` for an unknown feature."""
    pool_size: int
    """N_f before the cut: `len(candidates)` unless Top-k cut the pool."""

    @property
    def listed_truth(self) -> int | None:
        """The structure that is the right answer: the true one if it is listed, else `None`,
        the answer `<unlisted>`."""
        if self.true_molecule is None or self.true_molecule not in self.candidates:
            return None
        return self.true_molecule


@dataclass
class MassSpecTruth:
    layout: Layout
    options: MassSpecOptions
    filter_indices: np.ndarray
    """`[filter, molecule leaf]`, filters in the order of `layout.filters`."""
    contamination: float
    expected_features_per_run: float
    unknown_rate: float
    outside_detection: float
    """p_o: the probability that an outside molecule is detected in a run. 0 without a pool."""
    features: list[Feature]
    species_with_runs: np.ndarray
    densities: HistogramDensities | None = None
    """The fitted densities under Top-k."""
    calibration: Calibration | None = None
    """The calibration set the densities are fit on, under Top-k."""

    @property
    def outside_rate(self) -> float:
        """tau, the outside rate under which the model is exact: the odds p_o / (1 - p_o)."""
        return self.outside_detection / (1.0 - self.outside_detection)

    @property
    def n_outside_features(self) -> int:
        """The features whose true structure is an outside molecule."""
        n_leaves = self.filter_indices.shape[1]
        return sum(
            f.true_molecule is not None and f.true_molecule >= n_leaves
            for f in self.features
        )

    @property
    def n_cut_features(self) -> int:
        """The features whose pool is longer than the list."""
        return sum(f.pool_size > len(f.candidates) for f in self.features)

    @property
    def n_truths_below_k(self) -> int:
        """The features of a detected structure that Top-k left unlisted."""
        return sum(
            f.true_molecule is not None and f.listed_truth is None for f in self.features
        )

    @property
    def n_runs(self) -> int:
        return len(self.species_with_runs) * self.layout.runs_per_species


def simulate(
    rng: np.random.Generator,
    field: np.ndarray,
    layout: Layout,
    options: MassSpecOptions = MassSpecOptions(),
    contamination: float = CONTAMINATION,
    calibration_rng: np.random.Generator | None = None,
) -> MassSpecTruth:
    """Draw the filter probabilities of every filter, then every run's features, under
    `field`.

    `field` is `[species_leaf, molecule_leaf]`. Under Top-k the calibration set draws from
    `calibration_rng`, its own stream, so that it leaves every draw from `rng` as it is.
    """
    n_species, n_molecules = field.shape
    n_structures = n_molecules + options.outside_pool
    if options.top_k is None:
        if n_structures < options.max_candidates:
            raise ValueError(
                f"A feature can propose {options.max_candidates} structures, so the molecule "
                f"leaves and the outside pool need that many together; they have {n_structures}."
            )
    elif n_structures <= options.top_k:
        raise ValueError(
            f"Top-k cuts the pools longer than k = {options.top_k}, so the molecule leaves and "
            f"the outside pool need more than k together; they have {n_structures}."
        )
    elif options.fit_densities and calibration_rng is None:
        raise ValueError("Top-k fits its densities on a calibration set, which needs its own rng.")
    if layout.n_species_with_runs is None:
        species_with_runs = np.arange(n_species)
    else:
        if layout.n_species_with_runs > n_species:
            raise ValueError(
                f"The {layout.name} layout has runs for {layout.n_species_with_runs} "
                f"species, but the tree has {n_species} species leaves."
            )
        species_with_runs = np.sort(
            rng.choice(n_species, layout.n_species_with_runs, replace=False)
        )

    filters = layout.filters
    filter_indices = rng.choice(
        N_FILTER_LEVELS,
        size=(len(filters), n_molecules),
        p=filter_bin_masses(*options.filter_proba_prior_parameters),
    ).astype(np.uint8)
    # [filter, species with runs, molecule leaf]
    p_detect = np.where(
        field[species_with_runs], filter_probability(filter_indices[:, None, :]), contamination
    )
    # Every species has the same runs under every filter. The mean over filters and species
    # is therefore the mean over runs.
    expected = float(p_detect.sum(axis=2).mean())
    if expected <= 0.0:
        raise ValueError("No molecule can be detected, so there is nothing to simulate.")

    # Every outside molecule is detected in a run with probability p_o, and p_o is set
    # so that a run has OUTSIDE_FEATURE_RATIO times as many outside features as the
    # molecule features it expects.
    outside_detection = 0.0
    if options.outside_pool > 0:
        outside_detection = OUTSIDE_FEATURE_RATIO * expected / options.outside_pool
        if outside_detection >= 1.0:
            raise ValueError(
                f"The outside pool of {options.outside_pool} is too small for "
                f"{OUTSIDE_FEATURE_RATIO:g} times the {expected:.1f} molecule features "
                f"a run expects: every outside molecule would be detected."
            )

    calibration = densities = None
    if options.top_k is not None and options.fit_densities:
        calibration = _calibrate(calibration_rng, options, n_structures)
        densities = HistogramDensities.fit(calibration)

    features: list[Feature] = []
    for row, species in enumerate(species_with_runs):
        for f, filter_label in enumerate(filters):
            for repeat in range(layout.runs_per_filter):
                run = f * layout.runs_per_filter + repeat
                detected = np.flatnonzero(rng.random(n_molecules) < p_detect[f, row])
                parts = [detected]
                if options.outside_pool > 0:
                    parts.append(
                        n_molecules
                        + np.flatnonzero(rng.random(options.outside_pool) < outside_detection)
                    )
                parts.append(np.full(rng.poisson(expected), -1))
                sources = np.concatenate(parts).astype(int)
                for number, source in enumerate(rng.permutation(sources)):
                    features.append(
                        _draw_feature(
                            rng, options, densities, int(species), f"extract_{repeat + 1}",
                            f"run_{run + 1}", filter_label, f"feature_{number}",
                            int(source), n_structures,
                        )
                    )
    return MassSpecTruth(
        layout=layout,
        options=options,
        filter_indices=filter_indices,
        contamination=contamination,
        expected_features_per_run=expected,
        unknown_rate=expected / n_structures,
        outside_detection=outside_detection,
        features=features,
        species_with_runs=species_with_runs,
        densities=densities,
        calibration=calibration,
    )


def _calibrate(
    rng: np.random.Generator, options: MassSpecOptions, n_structures: int
) -> Calibration:
    """The calibration set: features drawn and cut as the scenario's are, each of a true
    structure, of which only the listed rows are kept."""
    scores, is_true, lengths, pools = [], [], [], []
    for _ in range(options.calibration_features):
        source = int(rng.integers(n_structures))
        candidates, x, _, pool_size = _draw_list(rng, options, source, n_structures)
        scores.append(x)
        is_true.append(candidates == source)
        lengths.append(len(x))
        pools.append(pool_size)
    return Calibration(
        scores=np.concatenate(scores),
        is_true=np.concatenate(is_true),
        list_lengths=np.array(lengths),
        pool_sizes=np.array(pools),
    )


def _draw_pool_size(
    rng: np.random.Generator, options: MassSpecOptions, n_structures: int
) -> int:
    """N_f under Top-k: log-normal, rounded, and clipped to 1 and to the structures there are."""
    n = round(options.pool_median * math.exp(options.pool_spread * rng.standard_normal()))
    return min(max(n, 1), n_structures)


def _draw_list(
    rng: np.random.Generator, options: MassSpecOptions, source: int, n_structures: int
) -> tuple[np.ndarray, np.ndarray, float | None, int]:
    """The listed structures of a feature of structure `source`, or of an unknown one when
    `source` is -1, with their scores, the true structure's score, listed or not, and N_f.

    Structures are numbered molecule leaves first, then the outside pool. A feature draws
    its decoys uniformly from all of them. Under Top-k it lists the top k of its pool.
    """
    if options.top_k is None:
        n_pool = int(rng.integers(1, options.max_candidates + 1))
    else:
        n_pool = _draw_pool_size(rng, options, n_structures)
    if source < 0:
        candidates = rng.choice(n_structures, n_pool, replace=False)
    else:
        others = np.delete(np.arange(n_structures), source)
        candidates = np.concatenate(
            [[source], rng.choice(others, n_pool - 1, replace=False)]
        )
    candidates = rng.permutation(candidates)

    # (0, 1], so no score is exactly 0 and no log correct density is infinite.
    u = 1.0 - rng.random(n_pool)
    correct = u ** (1.0 / options.correct_shape)
    # Each score is its distribution's inverse CDF at u, so every incorrect density draws
    # the same u and a sweep over it changes the wrong scores and nothing else.
    # Beta(shape, 1) inverts to u ** (1 / shape).
    if options.g0_draw_shape is None:
        wrong = u ** (1.0 / options.incorrect_shape)
    else:
        wrong = betaincinv(options.g0_draw_shape, G0_SHAPE_B, u)
    is_true = candidates == source
    x = np.where(is_true, correct, wrong)
    true_score = float(x[is_true][0]) if source >= 0 else None

    if options.top_k is not None and options.topk_cut and n_pool > options.top_k:
        listed = np.sort(np.argsort(-x, kind="stable")[: options.top_k])
        candidates, x = candidates[listed], x[listed]
    return candidates, x, true_score, n_pool


def _draw_feature(
    rng: np.random.Generator,
    options: MassSpecOptions,
    densities: HistogramDensities | None,
    species: int,
    extract: str,
    run: str,
    filter_label: str,
    feature: str,
    source: int,
    n_structures: int,
) -> Feature:
    """One feature of structure `source`, or an unknown one when `source` is -1, with the
    log densities at its scores: `densities` under Top-k, else the options' own."""
    candidates, x, true_score, pool_size = _draw_list(rng, options, source, n_structures)
    if densities is not None:
        log_correct, log_incorrect = densities.at(x)
    else:
        log_correct = np.log(options.correct_shape) + (options.correct_shape - 1.0) * np.log(x)
        if options.g0_draw_shape is None:
            log_incorrect = np.full(len(x), options.log_incorrect_density)
        else:
            log_incorrect = written_log_g0(x)
    return Feature(
        species=species,
        extract=extract,
        run=run,
        filter=filter_label,
        feature=feature,
        candidates=candidates,
        scores=x,
        log_correct=log_correct,
        log_incorrect=log_incorrect,
        true_molecule=None if source < 0 else source,
        true_score=true_score,
        pool_size=pool_size,
    )


def structure_names(molecules: TreeIndex, outside_pool: int) -> np.ndarray:
    """The name of every structure number: the molecule leaves, then the outside pool.

    An outside molecule is named `outside_<i>`, which no tree node is.
    """
    return np.array(
        molecules.leaf_names() + [f"{OUTSIDE_PREFIX}{i}" for i in range(outside_pool)]
    )


def write_data(
    path: pathlib.Path,
    truth: MassSpecTruth,
    species: TreeIndex,
    molecules: TreeIndex,
) -> None:
    """The loader's seven columns, each run under its own filter."""
    species_names = species.leaf_names()
    molecule_names = structure_names(molecules, truth.options.outside_pool)
    frames = [
        pd.DataFrame(
            {
                "species": species_names[f.species],
                "extract": f.extract,
                "run": f.run,
                "filter": f.filter,
                "feature": f.feature,
                "molecule": molecule_names[f.candidates],
                "log_evidence_ratio": f.log_correct - f.log_incorrect,
            }
        )
        for f in truth.features
    ]
    pd.concat(frames, ignore_index=True).to_csv(path, sep="\t", index=False)


def write_assignment(
    path: pathlib.Path,
    truth: MassSpecTruth,
    species: TreeIndex,
    molecules: TreeIndex,
) -> None:
    """The true assignment, in the layout of the C++ assignment posterior.

    One row per species, run, feature and explanation: every candidate and `<unlisted>`.
    The true explanation has the fraction 1 and every other row 0, so the files join row by
    row. `<unlisted>` is the answer of a feature with no molecule. Under Top-k it is also the
    answer of a feature whose true structure ranks below k.
    """
    species_names = species.leaf_names()
    molecule_names = structure_names(molecules, truth.options.outside_pool)
    rows = []
    for f in truth.features:
        for molecule in f.candidates:
            rows.append(
                (
                    species_names[f.species],
                    f.extract,
                    f.run,
                    f.feature,
                    molecule_names[molecule],
                    int(molecule == f.true_molecule),
                )
            )
        rows.append(
            (
                species_names[f.species],
                f.extract,
                f.run,
                f.feature,
                UNLISTED,
                int(f.listed_truth is None),
            )
        )
    pd.DataFrame(
        rows, columns=["species", "extract", "run", "feature", "molecule", "fraction"]
    ).to_csv(path, sep="\t", index=False)


def truth_values(truth: MassSpecTruth, molecules: TreeIndex) -> dict[str, object]:
    """The true parameters, for `simulated_parameters.txt`.

    `filter_proba_<filter>_<leaf>` and `contamination_proba` are the names the C++
    trace gives its parameters, filter-major as the C++ lays them out. `ms_unknown_rate`
    is the name of the C++ option rho is passed by, and `ms_lambda` has no C++
    counterpart. A filter probability is the byte index the C++ stores; the probability
    is `(index + 0.5) / 255`.
    """
    values: dict[str, object] = {
        filter_parameter_name(filter_label, name): int(index)
        for filter_label, indices in zip(truth.layout.filters, truth.filter_indices)
        for name, index in zip(molecules.leaf_names(), indices)
    }
    values[CONTAMINATION_PARAMETER] = truth.contamination
    values[LAMBDA_PARAMETER] = truth.expected_features_per_run
    values[UNKNOWN_RATE_PARAMETER] = truth.unknown_rate
    # Only a scenario with a pool names them, so that one without is as it was.
    if truth.options.outside_pool > 0:
        values[OUTSIDE_POOL_PARAMETER] = truth.options.outside_pool
        values[OUTSIDE_DETECTION_PARAMETER] = truth.outside_detection
        values[OUTSIDE_RATE_PARAMETER] = truth.outside_rate
    return values
