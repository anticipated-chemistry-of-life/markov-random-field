"""Select the species of an inference scope, and build the trees and tables of that scope."""

from dataclasses import dataclass

import polars as pl

from scope_preparation.lotus import MOLECULE_RANKS, RANKS


class ScopeError(Exception):
    """A scope that names no set of species this module can prepare."""


# The ranks of a species' lineage, itself included, from the root to the leaf.
LINEAGE = [*RANKS, "species"]


@dataclass(frozen=True)
class Scope:
    # The rows of the species table that the scope holds.
    lineages: pl.DataFrame
    # For each domain of those rows, where its tree starts: the position of the rank in
    # RANKS, and the name at that rank.
    roots: dict[str, tuple[int, str]]


def _resolve(species: pl.DataFrame, taxon: str) -> tuple[str, str]:
    """The rank and the name of `taxon`, written as `name` or as `rank:name`."""
    qualifier, colon, rest = taxon.partition(":")
    qualified = bool(colon) and qualifier in LINEAGE
    name = rest if qualified else taxon
    asked = [qualifier] if qualified else LINEAGE
    ranks = [rank for rank in asked if (species[rank] == name).any()]
    if not ranks:
        raise ScopeError(
            f"unknown taxon '{taxon}': no LOTUS species has it in its lineage"
        )
    if len(ranks) > 1:
        raise ScopeError(
            f"ambiguous taxon '{taxon}': it occurs at the ranks {', '.join(ranks)}. "
            f"Name the rank, as in {ranks[0]}:{name}"
        )
    return ranks[0], name


def _ancestors(rows: pl.DataFrame, rank: str) -> list[str | None]:
    """The names that the lineages of one taxon give at each rank from the domain down to
    `rank`, the species rank excluded. None where they give no name, or more than one."""
    values = [rows[column].drop_nulls().unique() for column in RANKS]
    return [
        value.item() if len(value) == 1 else None
        for value in values[: LINEAGE.index(rank) + 1]
    ]


def _root(taxa: list[list[str | None]]) -> tuple[int, str]:
    """The closest ancestor that the taxa of one domain share. A taxon is its own ancestor,
    a species excepted, so one taxon above the species rank is its own root."""
    shared = [
        (position, names[0])
        for position, names in enumerate(zip(*taxa))
        if names[0] is not None and len(set(names)) == 1
    ]
    return shared[-1]


def select(species: pl.DataFrame, taxa: list[str] | None) -> Scope:
    """The scope of `taxa`, or of all of LOTUS for None.

    A species belongs to a taxon by its own lineage, not by a walk down the merged tree: some
    genus names stand for two genera, in two kingdoms. The taxa of one domain are rooted at
    their closest shared ancestor. LOTUS has no node above the domains.
    """
    if taxa is None:
        domains = species["domain"].unique()
        return Scope(species, {domain: (0, domain) for domain in domains})

    parts = []
    anchors: dict[str, list[list[str | None]]] = {}
    for rank, name in {_resolve(species, taxon) for taxon in taxa}:
        part = species.filter(pl.col(rank) == name)
        parts.append(part)
        for (domain,), rows in part.group_by("domain"):
            anchors.setdefault(domain, []).append(_ancestors(rows, rank))
    return Scope(
        pl.concat(parts).unique(subset=LINEAGE),
        {domain: _root(of_domain) for domain, of_domain in anchors.items()},
    )


def node_name(name: str) -> str:
    """The name of a node in the trees, and so in every file that `acol` reads or writes."""
    return name.replace(" ", "_")


def node_names(column: str) -> pl.Expr:
    """`node_name` of each value of `column`."""
    return pl.col(column).str.replace_all(" ", "_")


def _tree(edges: set[tuple[str, str]]) -> pl.DataFrame:
    """The tree of the (child, parent) `edges`. A child with two parents keeps the
    alphabetically first, so that the tree is the same every time."""
    return (
        pl.DataFrame(list(edges), schema=["child", "parent"], orient="row")
        .select(node_names("child"), node_names("parent"), branch_length=pl.lit(0.5))
        .sort("child", "parent")
        .unique(subset="child", keep="first", maintain_order=True)
    )


def _edges(nodes: list[str]) -> zip:
    """The (child, parent) pairs of one lineage, given from the root to the leaf."""
    return zip(nodes[1:], nodes)


def species_tree(scope: Scope) -> pl.DataFrame:
    """The tree of the scope: its leaves are the species of the scope, and nothing else."""
    species = set(scope.lineages["species"])
    paths = []
    for domain, *ranks, leaf in scope.lineages.select(LINEAGE).iter_rows():
        position, root = scope.roots[domain]
        # A lineage names each node once, and a species is a leaf wherever its name stands.
        above = dict.fromkeys([root, *ranks[position:]])
        paths.append((domain, [n for n in above if n and n not in species], leaf))

    # A name that two domains use is one node, in one of them: a root's own domain, or else
    # the alphabetically first. The other domain's lineages pass over it, so that no species
    # moves to another domain and no domain loses its root.
    owner = {root: domain for domain, (_, root) in scope.roots.items()}
    for domain, above, _ in sorted(paths):
        for name in above:
            owner.setdefault(name, domain)

    edges = set()
    for domain, above, leaf in paths:
        edges.update(_edges([*(n for n in above if owner[n] == domain), leaf]))
    tree = _tree(edges)

    # A node that lost its children to another parent is not a leaf of the scope.
    leaves = [node_name(name) for name in species]
    while True:
        childless = ~(
            pl.col("child").is_in(tree["parent"].implode())
            | pl.col("child").is_in(leaves)
        )
        pruned = tree.filter(~childless)
        if pruned.height == tree.height:
            return tree
        tree = pruned


def molecule_tree(reports: pl.DataFrame) -> pl.DataFrame:
    """The tree of the molecules of all of LOTUS.

    Each rank of a lineage is the child of the next rank above it that is not null.
    """
    edges = set()
    for lineage in reports.select(MOLECULE_RANKS).unique().iter_rows():
        nodes = [node for node in lineage if node is not None]
        # Two adjacent ranks can reuse one label. A node cannot be its own parent.
        edges.update((child, parent) for child, parent in _edges(nodes) if child != parent)
    return _tree(edges)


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
        .select(node_names(column).alias(header), "count")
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
            species=node_names("species"), molecules=node_names("molecule")
        )
        .filter(
            pl.col("species").is_in(species_tree["child"].implode()),
            pl.col("molecules").is_in(molecule_tree["child"].implode()),
        )
        .unique()
        .sort("species", "molecules")
    )
