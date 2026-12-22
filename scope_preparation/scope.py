"""Select the species of an inference scope, and build the trees and tables of that scope."""

import polars as pl

from scope_preparation.lotus import MOLECULE_RANKS, RANKS


class ScopeError(Exception):
    """A scope that names no set of species this module can prepare."""


def select(species: pl.DataFrame, taxon: str) -> tuple[pl.DataFrame, list[str]]:
    """The rows of the species table whose own lineage holds `taxon`, and the lineage columns
    of the scope's species tree, from `taxon` down to the species.

    A species belongs to a taxon by its own lineage, not by a walk down the merged tree: some
    genus names stand for two genera, in two kingdoms.
    """
    ranks = [rank for rank in RANKS if (species[rank] == taxon).any()]
    if not ranks:
        if (species["species"] == taxon).any():
            raise ScopeError(
                f"'{taxon}' names a species; the scope must be a taxon above the species rank"
            )
        raise ScopeError(
            f"unknown taxon '{taxon}': no LOTUS species has it in its lineage"
        )
    if len(ranks) > 1:
        raise ScopeError(
            f"ambiguous taxon '{taxon}': it occurs at the ranks {', '.join(ranks)}"
        )
    rank = ranks[0]
    columns = [*RANKS[RANKS.index(rank) :], "species"]
    return species.filter(pl.col(rank) == taxon), columns


def _underscored(column: str) -> pl.Expr:
    return pl.col(column).str.replace_all(" ", "_")


def tree(lineages: pl.DataFrame, columns: list[str]) -> pl.DataFrame:
    """The tree of `lineages`, whose `columns` run from the root rank to the leaf rank.

    Each rank of a lineage is the child of the next rank above it that is not null. A child
    with two parents keeps the alphabetically first, so that the tree is the same every time.
    """
    edges = set()
    for lineage in lineages.select(columns).unique().iter_rows():
        nodes = [node for node in lineage if node is not None]
        # Two adjacent ranks can reuse one label. A node cannot be its own parent.
        edges.update(
            (child, parent)
            for parent, child in zip(nodes, nodes[1:])
            if child != parent
        )
    return (
        pl.DataFrame(list(edges), schema=["child", "parent"], orient="row")
        .select(_underscored("child"), _underscored("parent"), branch_length=pl.lit(0.5))
        .sort("child", "parent")
        .unique(subset="child", keep="first", maintain_order=True)
    )


def molecule_tree(reports: pl.DataFrame) -> pl.DataFrame:
    return tree(reports, MOLECULE_RANKS)


def leaf_count(tree: pl.DataFrame) -> int:
    return tree.filter(~pl.col("child").is_in(tree["parent"].implode())).height


def paper_counts(
    reports: pl.DataFrame, column: str, tree: pl.DataFrame, header: str
) -> pl.DataFrame:
    """Count the reports of each node of `column` that the tree holds, most reported first."""
    return (
        reports[column]
        .drop_nulls()
        .value_counts()
        .select(_underscored(column).alias(header), "count")
        .filter(pl.col(header).is_in(tree["child"].implode()))
        # Ties in the count break by name, so that the file is the same every time.
        .sort(["count", header], descending=[True, False])
    )


def records(
    reports: pl.DataFrame, species_tree: pl.DataFrame, molecule_tree: pl.DataFrame
) -> pl.DataFrame:
    """The LOTUS records: the (species, molecule) pairs whose two ends are in the trees."""
    return (
        reports.select(
            species=_underscored("species"), molecules=_underscored("molecule")
        )
        .filter(
            pl.col("species").is_in(species_tree["child"].implode()),
            pl.col("molecules").is_in(molecule_tree["child"].implode()),
        )
        .unique()
        .sort("species", "molecules")
    )
