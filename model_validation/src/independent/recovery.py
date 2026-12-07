"""Scores for how well inference recovers the field, the detection parameters and
the assignment.

Pure functions over arrays and frames, so the validator script only reads files.
"""

from __future__ import annotations

from collections.abc import Collection
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.stats import binom, rankdata

from .mass_spec import UNLISTED

NOMINAL_COVERAGE = 0.9
BAND_MASS = 0.95
CREDIBLE_MASS = 0.9


def coverage_band(n: int) -> tuple[float, float]:
    """The central 95% of Binomial(n, 0.9), as fractions of n."""
    tail = (1.0 - BAND_MASS) / 2.0
    low = binom.ppf(tail, n, NOMINAL_COVERAGE)
    high = binom.ppf(1.0 - tail, n, NOMINAL_COVERAGE)
    return float(low / n), float(high / n)


def coverage_passes(coverage: float, n: int) -> bool:
    low, high = coverage_band(n)
    return low <= coverage <= high


def is_covered(draws: np.ndarray, truth: np.ndarray) -> np.ndarray:
    """Whether each column's central 90% credible interval holds its truth.

    `draws` is `[sample, parameter]`.
    """
    tail = (1.0 - CREDIBLE_MASS) / 2.0
    lower, upper = np.quantile(draws, [tail, 1.0 - tail], axis=0)
    return (truth >= lower) & (truth <= upper)


@dataclass(frozen=True)
class CoverageRow:
    filter: str
    label: str
    """The stratum of runs present, one of `RUN_STRATA`'s labels."""
    n: int
    coverage: float
    passes: bool


# Inclusive run-count ranges; the last is open-ended.
RUN_STRATA = (("0", 0, 0), ("1", 1, 1), ("2", 2, 2), ("3-9", 3, 9), ("10+", 10, None))


def coverage_by_runs(
    draws: np.ndarray, truth: np.ndarray, filters: np.ndarray, runs_present: np.ndarray
) -> list[CoverageRow]:
    """Coverage per filter and per stratum of `runs_present`, the number of runs of the
    filter that a molecule is present in. `filters` is the filter label of each column.

    Rows come filter by filter, in sorted order of label. Each row passes on its own. A bias
    in one filter therefore shows in that filter's strata only.
    """
    covered = is_covered(draws, truth)
    rows = []
    for filter_label in sorted(set(filters)):
        of_filter = filters == filter_label
        for label, low, high in RUN_STRATA:
            mask = of_filter & (runs_present >= low)
            if high is not None:
                mask &= runs_present <= high
            n = int(mask.sum())
            if n:
                coverage = float(covered[mask].mean())
                rows.append(
                    CoverageRow(filter_label, label, n, coverage, coverage_passes(coverage, n))
                )
    return rows


def auc(truth: np.ndarray, score: np.ndarray) -> float:
    """Area under the ROC curve; ties count half. NaN when only one class is present."""
    positive = np.asarray(truth) == 1
    n_positive = int(positive.sum())
    n_negative = positive.size - n_positive
    if n_positive == 0 or n_negative == 0:
        return float("nan")
    ranks = rankdata(score)
    return float(
        (ranks[positive].sum() - n_positive * (n_positive + 1) / 2)
        / (n_positive * n_negative)
    )


@dataclass(frozen=True)
class ReliabilityRow:
    low: float
    high: float
    n: int
    predicted: float
    """Mean predicted P(Y=1) in the bin."""
    observed: float
    """Fraction of the bin's cells that are truly 1."""


def reliability_table(
    truth: np.ndarray, predicted: np.ndarray, n_bins: int = 10
) -> list[ReliabilityRow]:
    """Predicted P(Y=1) against the true Y, in equal-width bins; empty bins are skipped."""
    # The top bin includes 1.0.
    bin_of = np.minimum((predicted * n_bins).astype(int), n_bins - 1)
    rows = []
    for b in range(n_bins):
        mask = bin_of == b
        if mask.any():
            rows.append(
                ReliabilityRow(
                    b / n_bins,
                    (b + 1) / n_bins,
                    int(mask.sum()),
                    float(predicted[mask].mean()),
                    float(truth[mask].mean()),
                )
            )
    return rows


@dataclass(frozen=True)
class FieldScore:
    n: int
    auc: float
    reliability: list[ReliabilityRow]


def _posterior_on_cells(truth: pd.DataFrame, posterior: pd.DataFrame) -> pd.DataFrame:
    """The cells of `truth` with their posterior P(Y=1) as `fraction_of_one`.

    The C++ Y posterior lists only the cells that carry one. Any other cell was never a
    one, so its fraction is 0.
    """
    merged = truth[["species", "molecules", "Y_state"]].merge(
        posterior[["species", "molecules", "fraction_of_one"]],
        on=["species", "molecules"],
        how="left",
    )
    merged["fraction_of_one"] = merged["fraction_of_one"].fillna(0.0)
    return merged


def field_scores(
    truth: pd.DataFrame, posterior: pd.DataFrame, species_with_runs: set[str]
) -> dict[str, FieldScore]:
    """AUC and a reliability table for P(Y=1), for species with and without runs.

    `truth` lists every cell with its `Y_state`. `posterior` is the C++ Y posterior,
    which lists only the cells that carry one: any other cell was never a one.
    """
    merged = _posterior_on_cells(truth, posterior)
    has_runs = merged["species"].isin(species_with_runs).to_numpy()

    scores = {}
    for key, mask in (("with_runs", has_runs), ("without_runs", ~has_runs)):
        y = merged["Y_state"].to_numpy()[mask]
        p = merged["fraction_of_one"].to_numpy()[mask]
        scores[key] = FieldScore(int(mask.sum()), auc(y, p), reliability_table(y, p))
    return scores


@dataclass(frozen=True)
class FalsePresence:
    n: int
    """Cells scored."""
    mean: float
    """Mean posterior P(Y=1) over them. NaN when there are none."""


def false_presence(
    truth: pd.DataFrame,
    posterior: pd.DataFrame,
    lotus: pd.DataFrame,
    species_with_runs: set[str],
) -> FalsePresence:
    """The field's posterior on the absent cells that only a run observes.

    A cell counts when its truth is 0, it has no LOTUS record, and its species has at
    least one run. In a LOTUS+MS run nothing else observes such a cell, so a rise of
    this mean between two runs is false presence that mass spectrometry put into the
    field. `truth` lists every cell with its `Y_state`, `posterior` is the C++ Y
    posterior, and `lotus` lists the cells that have a record.
    """
    merged = _posterior_on_cells(truth, posterior)
    cells = pd.MultiIndex.from_frame(merged[["species", "molecules"]])
    has_record = cells.isin(pd.MultiIndex.from_frame(lotus[["species", "molecules"]]))
    counted = (
        (merged["Y_state"] == 0)
        & merged["species"].isin(species_with_runs)
        & ~has_record
    )
    posterior_on_counted = merged.loc[counted, "fraction_of_one"]
    return FalsePresence(
        n=int(counted.sum()),
        mean=float(posterior_on_counted.mean()) if counted.any() else float("nan"),
    )


def runs_present(
    truth: pd.DataFrame, runs: pd.DataFrame, parameters: list[tuple[str, str]]
) -> np.ndarray:
    """For each (filter, molecule) of `parameters`, the number of runs of that filter whose
    species truly carries the molecule.

    `truth` lists every cell with its `Y_state`; `runs` has one row per run, with its
    `species` and `filter`.
    """
    carried = truth.loc[truth["Y_state"] == 1, ["species", "molecules"]].astype(str)
    counts = (
        runs[["species", "filter"]]
        .astype(str)
        .merge(carried, on="species")
        .groupby(["filter", "molecules"])
        .size()
    )
    return counts.reindex(pd.MultiIndex.from_tuples(parameters), fill_value=0).to_numpy()


# --------------------------------------------------------------------------
# The assignment posterior
# --------------------------------------------------------------------------

FEATURE_KEY = ["species", "run", "feature"]
"""A run is keyed by its species and its run id, and a feature id is unique within its run."""
SUM_TOLERANCE = 1e-9
"""The C++ writes each fraction as the shortest text that reads back exactly, so a
feature's fractions sum to 1 to rounding of the sum alone."""


class AssignmentFormatError(ValueError):
    """The assignment posterior does not match the MS data file."""


def _feature_label(key: tuple) -> str:
    species, run, feature = key
    return f"feature {feature!r} (species {species!r}, run {run!r})"


def loaded_features(
    frame: pd.DataFrame, molecule_leaves: Collection[str]
) -> pd.DataFrame:
    """The rows of the features that the C++ loads: those with a molecule leaf among their
    proposed structures.

    A feature that proposes outside structures only has no candidate. The loader drops it,
    so the assignment posterior has no rows for it. With a large outside pool that is a
    real share of the features. `frame` is the MS data file or the true assignment.
    """
    has_leaf = frame["molecule"].isin(set(molecule_leaves)).groupby(
        [frame[k] for k in FEATURE_KEY]
    ).transform("any")
    return frame[has_leaf]


def check_assignment_format(data: pd.DataFrame, posterior: pd.DataFrame) -> None:
    """Every (run, feature) of `data` is present with all its proposed structures and
    `<unlisted>`, nothing else is, and each feature's fractions are in [0, 1] and sum to 1.

    `data` is the MS data file (one row per proposed structure, candidate or outside);
    `posterior` the C++ file, which has one row per proposed structure and `<unlisted>`.
    Raises `AssignmentFormatError`, naming the first offending feature.
    """
    expected: dict[tuple, set[str]] = {}
    for *key, molecule in data[FEATURE_KEY + ["molecule"]].itertuples(index=False):
        expected.setdefault(tuple(key), set()).add(str(molecule))
    for candidates in expected.values():
        candidates.add(UNLISTED)

    seen: dict[tuple, list[str]] = {}
    for *key, molecule in posterior[FEATURE_KEY + ["molecule"]].itertuples(index=False):
        seen.setdefault(tuple(key), []).append(str(molecule))

    for key in expected:
        if key not in seen:
            raise AssignmentFormatError(
                f"Assignment posterior has no rows for {_feature_label(key)}."
            )
    for key, molecules in seen.items():
        if key not in expected:
            raise AssignmentFormatError(
                f"Assignment posterior has rows for {_feature_label(key)}, "
                "which the MS data file does not have."
            )
        if len(molecules) != len(set(molecules)):
            raise AssignmentFormatError(
                f"Assignment posterior repeats a molecule for {_feature_label(key)}."
            )
        missing = expected[key] - set(molecules)
        if missing:
            raise AssignmentFormatError(
                f"Assignment posterior for {_feature_label(key)} lacks "
                f"{sorted(missing)}."
            )
        extra = set(molecules) - expected[key]
        if extra:
            raise AssignmentFormatError(
                f"Assignment posterior for {_feature_label(key)} has {sorted(extra)}, "
                "which are not its candidates."
            )

    # Unparseable text becomes NaN, which the range check below reports by feature.
    fractions = pd.to_numeric(posterior["fraction"], errors="coerce")
    for key, group in posterior.assign(fraction=fractions).groupby(FEATURE_KEY, sort=False):
        values = group["fraction"].to_numpy()
        if not ((values >= 0) & (values <= 1)).all():
            raise AssignmentFormatError(
                f"Assignment posterior for {_feature_label(key)} has a fraction "
                "outside [0, 1]."
            )
        total = float(values.sum())
        if abs(total - 1.0) > SUM_TOLERANCE:
            raise AssignmentFormatError(
                f"Assignment posterior for {_feature_label(key)} sums to {total!r}, "
                "not 1."
            )


@dataclass(frozen=True)
class AssignmentScore:
    n: int
    """Features scored."""
    accuracy: float
    """Fraction of features whose posterior mode is the true assignment."""
    mean_on_true_assignment: float
    """Mean posterior mass on the true assignment."""
    n_unknown_features: int
    mean_unknown_of_unknown_features: float
    """Mean posterior on the unknown molecule, over features whose truth is the unknown
    molecule: an outside structure, or no molecule (`<unlisted>`)."""
    n_molecule_features: int
    mean_unknown_of_molecule_features: float
    """Mean posterior on the unknown molecule, over features of a detected molecule."""


def assignment_scores(
    truth: pd.DataFrame, posterior: pd.DataFrame, molecule_leaves: Collection[str]
) -> AssignmentScore:
    """How well the assignment posterior recovers the true assignment.

    Both frames are in the C++ layout (`species extract run feature molecule fraction`),
    the truth with fraction 1 on the true assignment. The truth need not list a row for
    every row of the posterior: one it leaves out is 0. A truth row the posterior lacks
    is an error. The mode of a tie is the first row the file lists.

    A row whose molecule is not in `molecule_leaves` is the unknown molecule's: an
    outside structure, or `<unlisted>`. P(unknown) is the sum of those rows, and a truth
    on one of them is an unknown feature. A truth that is an outside structure is scored
    on its own row, as one that is a molecule leaf is.
    """
    lacking = truth.merge(
        posterior, on=FEATURE_KEY + ["molecule"], how="left", indicator=True
    )
    lacking = lacking[lacking["_merge"] == "left_only"]
    if len(lacking):
        first = lacking.iloc[0]
        raise AssignmentFormatError(
            f"Assignment posterior lacks {first['molecule']!r} of "
            f"{_feature_label(tuple(first[FEATURE_KEY]))}, a row of the true assignment."
        )
    merged = posterior.merge(
        truth, on=FEATURE_KEY + ["molecule"], how="left", suffixes=("_posterior", "_true")
    )
    merged["fraction_true"] = merged["fraction_true"].fillna(0)

    key = [merged[k] for k in FEATURE_KEY]
    grouped = merged.groupby(FEATURE_KEY, sort=False)
    is_true = merged["fraction_true"] == 1
    mode_is_true = grouped["fraction_posterior"].transform("idxmax") == merged.index
    mode_hit = (mode_is_true & is_true).groupby(key).any()

    mass_on_truth = merged["fraction_posterior"].where(is_true, 0.0)
    mean_on_true_assignment = mass_on_truth.groupby(key).sum()

    is_unknown_row = ~merged["molecule"].isin(set(molecule_leaves))
    unknown_mass = merged["fraction_posterior"].where(is_unknown_row, 0.0).groupby(key).sum()
    unknown_truth = (is_unknown_row & is_true).groupby(key).any()

    def mean(values: pd.Series) -> float:
        return float(values.mean()) if len(values) else float("nan")

    return AssignmentScore(
        n=len(mean_on_true_assignment),
        accuracy=float(mode_hit.mean()),
        mean_on_true_assignment=float(mean_on_true_assignment.mean()),
        n_unknown_features=int(unknown_truth.sum()),
        mean_unknown_of_unknown_features=mean(unknown_mass[unknown_truth]),
        n_molecule_features=int((~unknown_truth).sum()),
        mean_unknown_of_molecule_features=mean(unknown_mass[~unknown_truth]),
    )
