"""Turn the feature-probabilities export into the mass-spec file acol reads.

The export is ``feature_molecule_scores.csv``, the output of feature-probabilities'
``queries/feature_molecule_scores.sql``. Its columns are ``species, extract_id, run_id,
feature_id, inchikey_2d, ionization_mode, instrument_type, extraction_method,
log_correct_density, log_incorrect_density``. The output is a tab-separated file with
the header
``species extract run filter feature molecule log_correct_density log_incorrect_density``,
which ``--ms_data`` takes.

``run`` is the export's ``run_id``. ``filter`` is a label built from acquisition
conditions. ``--filter_by`` lists them, comma-separated, out of ``ionization_mode``,
``instrument_type`` and ``extraction_method``. The default is ``ionization_mode`` alone.
Each data set then splits its runs by ionization mode. The label joins the chosen
conditions with ``-``. Whitespace and ``_`` inside a condition also become ``-``. acol
rejects a filter label that holds either.

A species name is cut to its first two words, genus and species, because the trees
``data_prep.py`` writes end at the species rank: ``Prunus padus subsp. padus`` becomes
``Prunus_padus``. Runs of two infraspecific taxa of one species thus land on the same
leaf. Spaces in species and molecule names become underscores, as in those trees. So
names match the tree leaves exactly, and acol needs no naming rule of its own.

The script keeps every row. A feature's unknown weight scales with its number of rows,
candidate or not, so acol must see the rows it later skips. The script reads every value
as text, so a log density reaches acol exactly as feature-probabilities wrote it.

``--max_log_ratio`` caps the log likelihood ratio, ``log_correct_density -
log_incorrect_density``, which is all acol reads of the two densities. Far outside the
data the two densities were fitted on, both are tiny and their ratio grows without bound
(ratios up to e^252 in the Rosaceae export), so one such row decides its feature whatever
the unknown weight is. A row above the cap gets ``log_incorrect_density`` raised to
``log_correct_density`` minus the cap; ``log_correct_density`` and every row below the cap
stay as written. Without the option nothing is capped.

The export leaves both densities empty for a proposed structure the fitted model never
calibrated. The script stops on such a row instead of writing it, because acol cannot
weigh a candidate it has no likelihood ratio for. It stops the same way on a row that
lacks one of the conditions ``--filter_by`` chose, because such a row has no filter.
"""

import click
import polars as pl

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

MS_DATA_HEADER = [
    column
    for name in SCORES_TO_MS_DATA.values()
    for column in ([name, "filter"] if name == "run" else [name])
]

DENSITY_COLUMNS = [
    name for name in SCORES_TO_MS_DATA.values() if name.startswith("log_")
]


def is_blank(column: str) -> pl.Expr:
    return pl.col(column).is_null() | (pl.col(column).str.strip_chars() == "")


def missing_rows(ms_data: pl.DataFrame, columns: list[str]) -> pl.DataFrame:
    """The rows with an empty or null value in any of the columns."""
    return ms_data.filter(pl.any_horizontal(is_blank(column) for column in columns))


def filter_label(conditions: list[str]) -> pl.Expr:
    """The conditions joined with `-`. Whitespace and `_` inside a condition become `-`."""
    return pl.concat_str(
        [
            pl.col(c).str.strip_chars().str.replace_all(r"[\s_]", "-")
            for c in conditions
        ],
        separator="-",
    ).alias("filter")


def parse_filter_by(
    _ctx: click.Context, _param: click.Parameter, value: str
) -> list[str]:
    conditions = [c.strip() for c in value.split(",")]
    unknown = [c for c in conditions if c not in CONDITIONS]
    if unknown:
        raise click.BadParameter(
            f"unknown condition(s) {', '.join(map(repr, unknown))}; "
            f"choose from {', '.join(CONDITIONS)}."
        )
    return conditions


def check_complete(
    ms_data: pl.DataFrame, columns: list[str], scores: str, reason: str
) -> None:
    """Stop with the count and first rows when any of the columns is empty."""
    missing = missing_rows(ms_data, columns)
    if missing.height:
        raise click.ClickException(
            f"{missing.height} of {ms_data.height} rows in {scores} {reason} First rows:\n"
            f"{missing.head(5)}"
        )


def cap_log_ratio(ms_data: pl.DataFrame, max_log_ratio: float) -> pl.DataFrame:
    """Raise log_incorrect_density where the log ratio exceeds the cap; other rows keep their text."""
    log_correct = pl.col("log_correct_density").cast(pl.Float64)
    above = (
        log_correct - pl.col("log_incorrect_density").cast(pl.Float64)
    ) > max_log_ratio
    n_capped = ms_data.select(above.sum()).item()
    print(
        f"capped {n_capped} of {ms_data.height} rows at a log ratio of {max_log_ratio}"
    )
    return ms_data.with_columns(
        log_incorrect_density=pl.when(above)
        .then((log_correct - max_log_ratio).cast(pl.String))
        .otherwise(pl.col("log_incorrect_density"))
    )


@click.command()
@click.option(
    "--scores",
    type=click.Path(exists=True, dir_okay=False),
    default="feature_molecule_scores.csv",
    show_default=True,
    help="feature-probabilities export, comma-separated.",
)
@click.option(
    "--out",
    type=click.Path(dir_okay=False, writable=True),
    default="ms_data.tsv",
    show_default=True,
    help="Mass-spec file to write, tab-separated.",
)
@click.option(
    "--filter_by",
    default="ionization_mode",
    show_default=True,
    callback=parse_filter_by,
    help=(
        "Comma-separated acquisition conditions that make up the filter label, "
        f"from {', '.join(CONDITIONS)}."
    ),
)
@click.option(
    "--max_log_ratio",
    type=click.FloatRange(min=0, min_open=True),
    default=None,
    help=(
        "Cap on log_correct_density - log_incorrect_density, in nats. A row above it gets "
        "log_incorrect_density raised to log_correct_density minus the cap. No cap if not given."
    ),
)
def main(
    scores: str, out: str, filter_by: list[str], max_log_ratio: float | None
) -> None:
    ms_data = (
        pl.read_csv(scores, infer_schema=False)
        .select([*SCORES_TO_MS_DATA, *CONDITIONS])
        .rename(SCORES_TO_MS_DATA)
        .with_columns(
            pl.col("species")
            .str.strip_chars()
            .str.split(" ")
            .list.filter(pl.element() != "")
            .list.head(2)
            .list.join("_"),
            pl.col("molecule").str.replace_all(" ", "_"),
        )
    )
    check_complete(
        ms_data,
        DENSITY_COLUMNS,
        scores,
        "have no log density, so the fitted model never calibrated them.",
    )
    check_complete(
        ms_data,
        filter_by,
        scores,
        f"lack a condition of the filter label ({', '.join(filter_by)}).",
    )
    if max_log_ratio is not None:
        ms_data = cap_log_ratio(ms_data, max_log_ratio)
    ms_data = ms_data.with_columns(filter_label(filter_by)).select(MS_DATA_HEADER)
    ms_data.write_csv(out, separator="\t")
    print(f"wrote {ms_data.height} rows to {out}")


if __name__ == "__main__":
    main()
