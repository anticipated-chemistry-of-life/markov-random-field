"""Write the mass-spec file of a scope's annotated files, the one that `acol --ms_data` takes.

The file is tab-separated, with the columns MS_DATA_HEADER and one row per proposed structure
of every feature. The number of rows of a feature, candidate or not, scales its unknown weight
and is part of its evidence ratios (ADR-0022), so acol must see the rows it later skips. Every
value is read as text, so a log evidence ratio reaches acol exactly as feature-probabilities
wrote it.

`filter` is a label built from acquisition conditions, ionization mode alone by default. It
joins the chosen conditions with `-`. Whitespace and `_` inside a condition also become `-`,
because acol rejects a filter label that holds either.

A cap on the log evidence ratio replaces the value of a row above it. It was made for the
likelihood ratio, which grows without bound far outside the data it was fitted on. An evidence
ratio should not need it.

The export of the whole scope can take tens of GB, so it is read and written as a stream.
Its species are the names that the database stores, which `export-scores` holds to be those
of the metadata table. The same matching that selected the files gives each name its
species. The export is ordered by stored name, and the file by species, so the block of rows
of each stored name is copied to its place afterwards. Neither a sort nor one partial file
per species stays small in memory on that scale.
"""

import shlex
import shutil
import tempfile
from bisect import bisect_left
from itertools import accumulate
from pathlib import Path

import polars as pl

from scope_preparation import feature_probabilities, matching, settings
from scope_preparation.scope import node_name, node_names

SCORES_TO_MS_DATA = {
    "species": "species",
    "extract_id": "extract",
    "run_id": "run",
    "feature_id": "feature",
    "inchikey_2d": "molecule",
    "log_evidence_ratio": "log_evidence_ratio",
}

CONDITIONS = ["ionization_mode", "instrument_type", "extraction_method"]
DEFAULT_FILTER_BY = ["ionization_mode"]

MS_DATA_HEADER = [
    column
    for name in SCORES_TO_MS_DATA.values()
    for column in ([name, "filter"] if name == "run" else [name])
]

# The size of one read while the rows are put in order.
COPY_BYTES = 1 << 20


class MassSpecError(Exception):
    """Scores that cannot be written as mass-spec data."""


def _filter_label(conditions: list[str]) -> pl.Expr:
    return pl.concat_str(
        [
            pl.col(c).str.strip_chars().str.replace_all(r"[\s_]", "-")
            for c in conditions
        ],
        separator="-",
    ).alias("filter")


def _empty(columns: list[str]) -> pl.Expr:
    """Whether a row lacks any of the columns."""
    return pl.any_horizontal(
        pl.col(c).is_null() | (pl.col(c).str.strip_chars() == "") for c in columns
    )


def _check_complete(
    rows: pl.LazyFrame, columns: list[str], lacking: int, total: int, reason: str
) -> None:
    """Stop with the first rows when `lacking` rows lack any of the columns."""
    if lacking:
        first = rows.filter(_empty(columns)).head(5).collect(engine="streaming")
        raise MassSpecError(
            f"{lacking} of {total} rows of the scores {reason}\nFirst rows:\n{first}"
        )


def _apply_model_advice(sources: settings.Sources, table: Path, model_id: int) -> str:
    command = shlex.join(
        feature_probabilities.annotate_command(sources, table.resolve())
    )
    return (
        f"have no log evidence ratio under calibration model {model_id}.\n"
        "If `annotate` has not applied that model to these runs yet, apply it yourself. "
        "It reuses every SIRIUS run, but it starts SIRIUS, so preparation does not do it "
        "when no file needs annotating:\n"
        f"  cd {shlex.quote(sources.feature_probabilities)} && {command}\n"
        "Then prepare this inference again by its name."
    )


def _ends_of_lines(path: Path, lines: list[int]) -> list[int]:
    """The offset in bytes at which each of the `lines`-th lines of `path` ends. `lines` is
    ascending.
    """
    ends = []
    wanted = iter(lines)
    line = next(wanted, None)
    seen = offset = 0
    with open(path, "rb") as source:
        while line is not None and (chunk := source.read(COPY_BYTES)):
            here = chunk.count(b"\n")
            while line is not None and line <= seen + here:
                length = bisect_left(
                    range(len(chunk) + 1),
                    line - seen,
                    key=lambda end: chunk.count(b"\n", 0, end),
                )
                ends.append(offset + length)
                line = next(wanted, None)
            seen += here
            offset += len(chunk)
    return ends


def _write_in_order(
    out: Path, unordered: Path, block_rows: list[int], order: list[int]
) -> None:
    """Write the header and then the blocks of lines of `unordered` in `order`. The blocks
    follow each other there and hold `block_rows` lines each.
    """
    ends = [0, *_ends_of_lines(unordered, list(accumulate(block_rows)))]
    with open(out, "wb") as sink, open(unordered, "rb") as source:
        sink.write(("\t".join(MS_DATA_HEADER) + "\n").encode())
        for block in order:
            source.seek(ends[block])
            left = ends[block + 1] - ends[block]
            while left:
                chunk = source.read(min(left, COPY_BYTES))
                sink.write(chunk)
                left -= len(chunk)


def _write_rows(
    out: Path,
    work: Path,
    sources: settings.Sources,
    table: Path,
    species: pl.DataFrame,
    filter_by: list[str],
    max_log_ratio: float | None,
) -> int:
    """Export the scores of the files of `table` into `work` and write them to `out`.

    Gives the id of the calibration model of the export.
    """
    scores = work / "scores.csv"
    report = feature_probabilities.export_scores(sources, table, scores)
    model_id = report["calibration_model_id"]
    rows = (
        pl.scan_csv(scores, infer_schema=False)
        .select([*SCORES_TO_MS_DATA, *CONDITIONS])
        .rename(SCORES_TO_MS_DATA)
    )

    log_ratio = pl.col("log_evidence_ratio").cast(pl.Float64, strict=False)
    # `acol` refuses a value that is not finite, so the cap must not hide one.
    above = (
        pl.lit(False)
        if max_log_ratio is None
        else log_ratio.is_finite() & (log_ratio > max_log_ratio)
    )
    per_name = (
        rows.group_by("species", maintain_order=True)
        .agg(
            total=pl.len(),
            without_ratio=_empty(["log_evidence_ratio"]).sum(),
            without_condition=_empty(filter_by).sum(),
            capped=above.sum(),
        )
        .collect(engine="streaming")
    )
    total = per_name["total"].sum()
    _check_complete(
        rows,
        ["log_evidence_ratio"],
        per_name["without_ratio"].sum(),
        total,
        _apply_model_advice(sources, table, model_id),
    )
    _check_complete(
        rows,
        filter_by,
        per_name["without_condition"].sum(),
        total,
        f"lack a condition of the filter label ({', '.join(filter_by)}).",
    )

    stored = per_name["species"]
    matched = matching.match(stored, species)["species"]

    if max_log_ratio is not None:
        # A row above the cap takes a new text; every other row keeps its own.
        rows = rows.with_columns(
            log_evidence_ratio=pl.when(above)
            .then(pl.lit(str(max_log_ratio)))
            .otherwise(pl.col("log_evidence_ratio"))
        )
    unordered = work / "unordered.tsv"
    (
        rows.with_columns(
            species=pl.col("species").replace_strict(
                stored, [node_name(name) for name in matched]
            ),
            molecule=node_names("molecule"),
        )
        .with_columns(_filter_label(filter_by))
        .select(MS_DATA_HEADER)
        .sink_csv(unordered, separator="\t", include_header=False)
    )
    scores.unlink()
    # By species, and within one species in the order of the export.
    order = sorted(range(matched.len()), key=matched.to_list().__getitem__)
    _write_in_order(out, unordered, per_name["total"].to_list(), order)

    if max_log_ratio is not None:
        capped = per_name["capped"].sum()
        print(
            f"capped {capped} of {total} rows at a log evidence ratio of {max_log_ratio}"
        )
    print(f"Wrote {total} rows of mass-spec data")
    return model_id


def write(
    directory: Path,
    sources: settings.Sources,
    table: Path,
    species: pl.DataFrame,
    filter_by: list[str],
    max_log_ratio: float | None,
) -> int:
    """Write the mass-spec file of the files that `table` names into `directory`, and give
    the id of the calibration model of its values. `species` is the whole species table.

    The file appears under its name only when it is complete, and the export that it is
    built from is removed.
    """
    out = directory / settings.MS_DATA
    partial = out.with_name(out.name + ".partial")
    # What an interrupted preparation can leave.
    out.unlink(missing_ok=True)
    remove_left_overs(directory)

    print("Exporting the scores", flush=True)
    try:
        with tempfile.TemporaryDirectory(prefix=".export-", dir=directory) as work:
            model_id = _write_rows(
                partial, Path(work), sources, table, species, filter_by, max_log_ratio
            )
        partial.replace(out)
    finally:
        partial.unlink(missing_ok=True)
    return model_id


def remove_left_overs(directory: Path) -> None:
    """Remove what an interrupted export left in `directory`."""
    (directory / (settings.MS_DATA + ".partial")).unlink(missing_ok=True)
    for left_over in directory.glob(".export-*"):
        shutil.rmtree(left_over)
