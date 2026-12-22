"""Annotate the files of a scope and write the mass-spec file that `acol --ms_data` takes.

The file is tab-separated, with the columns MS_DATA_HEADER and one row per proposed structure
of every feature. A feature's unknown weight scales with its number of rows, candidate or not,
so acol must see the rows it later skips. Every value is read as text, so a log density
reaches acol exactly as feature-probabilities wrote it.

`filter` is a label built from acquisition conditions, ionization mode alone by default. It
joins the chosen conditions with `-`. Whitespace and `_` inside a condition also become `-`,
because acol rejects a filter label that holds either.

A cap on the log likelihood ratio, `log_correct_density - log_incorrect_density`, raises
`log_incorrect_density` of a row above it. Far outside the data that the two densities were
fitted on, both are tiny and their ratio grows without bound, so one such row decides its
feature whatever the unknown weight is.

The export of feature-probabilities names a species as its database stores it, which need not
be what selected the file. So the files of one species are exported on their own, and their
rows take that species. This also keeps one export small next to the whole scope's.
"""

import shlex
import shutil
import tempfile
from pathlib import Path

import polars as pl

from scope_preparation import feature_probabilities, settings
from scope_preparation.feature_probabilities import SelectedFile, Selection

SCORES_TO_MS_DATA = {
    "species": "species",
    "extract_id": "extract",
    "run_id": "run",
    "feature_id": "feature",
    "inchikey_2d": "molecule",
    "log_correct_density": "log_correct_density",
    "log_incorrect_density": "log_incorrect_density",
}

CONDITIONS = ["ionization_mode", "instrument_type", "extraction_method"]
DEFAULT_FILTER_BY = ["ionization_mode"]

MS_DATA_HEADER = [
    column
    for name in SCORES_TO_MS_DATA.values()
    for column in ([name, "filter"] if name == "run" else [name])
]

DENSITY_COLUMNS = [
    name for name in SCORES_TO_MS_DATA.values() if name.startswith("log_")
]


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


def _read_scores(scores: Path, species: str) -> pl.DataFrame:
    """The export `scores` of the files of `species`, under the mass-spec column names.

    Names take underscores for spaces, as the leaves of the trees do.
    """
    return (
        pl.read_csv(scores, infer_schema=False)
        .select([*SCORES_TO_MS_DATA, *CONDITIONS])
        .rename(SCORES_TO_MS_DATA)
        .with_columns(
            species=pl.lit(species.replace(" ", "_")),
            molecule=pl.col("molecule").str.replace_all(" ", "_"),
        )
    )


def _check_complete(rows: pl.DataFrame, columns: list[str], reason: str) -> None:
    """Stop with the count and first rows when any of the columns is empty."""
    missing = rows.filter(
        pl.any_horizontal(
            pl.col(c).is_null() | (pl.col(c).str.strip_chars() == "") for c in columns
        )
    )
    if missing.height:
        raise MassSpecError(
            f"{missing.height} of {rows.height} rows of the scores of "
            f"{rows['species'][0]} {reason}\nFirst rows:\n{missing.head(5)}"
        )


def _cap_log_ratio(rows: pl.DataFrame, max_log_ratio: float) -> tuple[pl.DataFrame, int]:
    """Raise log_incorrect_density where the log ratio exceeds the cap; other rows keep
    their text. Also gives the number of rows that were raised.
    """
    log_correct = pl.col("log_correct_density").cast(pl.Float64)
    above = (
        log_correct - pl.col("log_incorrect_density").cast(pl.Float64)
    ) > max_log_ratio
    capped = rows.with_columns(
        log_incorrect_density=pl.when(above)
        .then((log_correct - max_log_ratio).cast(pl.String))
        .otherwise(pl.col("log_incorrect_density"))
    )
    return capped, rows.select(above.sum()).item()


def _apply_model_advice(sources: dict, table: Path, model: dict) -> str:
    command = shlex.join(
        feature_probabilities.annotate_command(sources, table.resolve())
    )
    return (
        f"have no log density under the calibration model {model['artifact_path']}.\n"
        "If `annotate` has not applied that model to these runs yet, apply it yourself. "
        "It reuses every SIRIUS run, but it starts SIRIUS, so preparation does not do it "
        "when no file needs annotating:\n"
        f"  cd {shlex.quote(sources['feature_probabilities'])} && {command}\n"
        "Then prepare this inference again by its name."
    )


def _write_rows(
    out: Path,
    work: Path,
    sources: dict,
    selection: Selection,
    table: Path,
    options: dict,
) -> dict:
    """Export the scores species by species into `work` and append them to `out`.

    Gives the calibration model of the exports.
    """
    files: dict[str, list[SelectedFile]] = {}
    for file in selection.files:
        files.setdefault(file.species, []).append(file)

    filter_by, max_log_ratio = options["filter_by"], options["max_log_ratio"]
    model = None
    # The species that each run was exported for.
    species_of_run: dict[str, str] = {}
    written = capped = 0
    with open(out, "wb") as sink:
        for number, species in enumerate(sorted(files), start=1):
            print(
                f"Exporting the scores of {species} ({number} of {len(files)})",
                flush=True,
            )
            species_table = work / f"metadata{table.suffix}"
            feature_probabilities.write_table(
                species_table, selection.header, files[species]
            )
            scores = work / "scores.csv"
            report = feature_probabilities.export_scores(sources, species_table, scores)
            exported_with = {
                "id": report["kde_model_id"],
                "artifact_path": report["kde_model_artifact_path"],
            }
            if model not in (None, exported_with):
                raise MassSpecError(
                    "a new calibration model was fitted while the scores were exported; "
                    "prepare this inference again by its name"
                )
            model = exported_with

            rows = _read_scores(scores, species)
            scores.unlink()
            for run in rows["run"].unique(maintain_order=True):
                other = species_of_run.setdefault(run, species)
                if other != species:
                    names = [f.filename for f in (*files[other], *files[species])]
                    raise MassSpecError(
                        f"SIRIUS run {run} belongs to files of both {other} and "
                        f"{species}: some of these files have identical bytes, and one "
                        "run cannot count for two species. Correct the metadata table: "
                        + ", ".join(names)
                    )
            _check_complete(rows, DENSITY_COLUMNS, _apply_model_advice(sources, table, model))
            _check_complete(
                rows,
                filter_by,
                f"lack a condition of the filter label ({', '.join(filter_by)}).",
            )
            if max_log_ratio is not None:
                rows, raised = _cap_log_ratio(rows, max_log_ratio)
                capped += raised
            rows.with_columns(_filter_label(filter_by)).select(
                MS_DATA_HEADER
            ).write_csv(sink, separator="\t", include_header=number == 1)
            written += rows.height
    if max_log_ratio is not None:
        print(f"capped {capped} of {written} rows at a log ratio of {max_log_ratio}")
    print(f"Wrote {written} rows of mass-spec data")
    return model


def write(
    directory: Path,
    sources: dict,
    selection: Selection,
    needs_annotating: bool,
    options: dict,
) -> dict:
    """Write the mass-spec file of `selection` into `directory`, and give the calibration
    model of its densities.

    `annotate`, which starts SIRIUS, runs only with `needs_annotating`. The file appears
    under its name only when it is complete, and the exports that it is built from are
    removed.
    """
    table = feature_probabilities.scope_table(directory, sources)
    out = directory / settings.MS_DATA
    partial = out.with_name(out.name + ".partial")
    # What an interrupted preparation can leave.
    out.unlink(missing_ok=True)
    for left_over in directory.glob(".export-*"):
        shutil.rmtree(left_over)

    if needs_annotating:
        feature_probabilities.annotate(sources, table)
    try:
        with tempfile.TemporaryDirectory(prefix=".export-", dir=directory) as work:
            model = _write_rows(
                partial, Path(work), sources, selection, table, options
            )
        partial.replace(out)
    finally:
        partial.unlink(missing_ok=True)
    return model
