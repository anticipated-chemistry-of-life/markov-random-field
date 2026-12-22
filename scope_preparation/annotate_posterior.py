"""Annotate the Y posterior of one launch with LOTUS metadata.

The table keeps the pairs of the posterior whose `fraction_of_one` exceeds
`FRACTION_THRESHOLD`, and adds to each:

- the species lineage, one column per rank above the species
- the molecule's 2D SMILES and its NPClassifier ranks
- whether the pair is a LOTUS record of the inference, one that the chain was given

A species that LOTUS places in two lineages gets the one it gives first, and a molecule gets
the lineage and the SMILES of its first LOTUS row.
"""

from pathlib import Path

import polars as pl

from scope_preparation import lotus, settings

FRACTION_THRESHOLD = 0.8


class AnnotationError(Exception):
    """A launch that has no posterior, or one that cannot be annotated."""


def _underscored(column: str) -> pl.Expr:
    # Node names in the trees, and so in the posterior, have no spaces.
    return pl.col(column).str.replace_all(" ", "_")


def _first_of_each(
    table: pl.DataFrame, node: str, ancestors: list[str], *extra: str
) -> pl.DataFrame:
    """One row per `node`, as its first row in `table` gives it."""
    return (
        table.select(_underscored(node), *map(_underscored, ancestors), *extra)
        .drop_nulls(node)
        .unique(subset=node, keep="first")
    )


def _posterior(path: Path) -> pl.DataFrame:
    """The pairs above the threshold. The file holds every pair, so it is not read whole."""
    return (
        pl.scan_csv(
            path,
            separator="\t",
            schema_overrides={
                "species": pl.String,
                "molecules": pl.String,
                "fraction_of_one": pl.Float64,
            },
        )
        .filter(pl.col("fraction_of_one") > FRACTION_THRESHOLD)
        .collect(engine="streaming")
    )


def annotate_posterior(inference: str, launch: str) -> Path:
    directory = settings.launch_dir(inference, launch)
    if not directory.is_dir():
        raise AnnotationError(
            f"there is no launch '{launch}' of inference '{inference}' at {directory}"
        )
    posterior_path = directory / settings.Y_POSTERIOR
    if not posterior_path.exists():
        raise AnnotationError(
            f"{directory} has no {settings.Y_POSTERIOR}: its chain has not finished"
        )
    data_directory = settings.inference_dir(inference)
    version = settings.read_json(data_directory / settings.SETTINGS)["lotus"]
    if version != lotus.VERSION:
        raise AnnotationError(
            f"'{inference}' was prepared from another LOTUS version than the one read "
            f"here\nprepared from: {version}\nread here:     {lotus.VERSION}"
        )

    posterior = _posterior(posterior_path)
    records = pl.read_csv(
        data_directory / settings.LOTUS_RECORDS,
        separator="\t",
        infer_schema=False,
    ).with_columns(already_in_lotus=pl.lit(True))
    data = lotus.read(settings.cache_dir())
    molecule_ranks = lotus.MOLECULE_RANKS[:-1]
    species = _first_of_each(data.species, "species", lotus.RANKS)
    molecules = _first_of_each(data.reports, "molecule", molecule_ranks, "smiles")

    annotated = (
        posterior.join(species, on="species", how="left")
        .join(molecules, left_on="molecules", right_on="molecule", how="left")
        .join(records, on=["species", "molecules"], how="left")
        .with_columns(pl.col("already_in_lotus").fill_null(False))
        # Ties in the fraction break by name, so that the file is the same every time.
        .sort(
            ["fraction_of_one", "species", "molecules"],
            descending=[True, False, False],
        )
        .select(
            "position",
            "Y_state",
            "fraction_of_one",
            *(pl.col(rank).alias(lotus.FILE_COLUMNS[rank]) for rank in lotus.RANKS),
            "species",
            "molecules",
            "smiles",
            *(pl.col(rank).alias(lotus.FILE_COLUMNS[rank]) for rank in molecule_ranks),
            "already_in_lotus",
        )
    )

    path = directory / settings.ANNOTATED_Y_POSTERIOR
    annotated.write_csv(path, separator="\t")
    print(f"Wrote {annotated.height} rows to {path}")
    return path
