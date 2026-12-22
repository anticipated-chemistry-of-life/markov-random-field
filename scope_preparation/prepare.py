"""Write one inference directory, or finish one that was interrupted."""

from pathlib import Path

from scope_preparation import lotus, scope, settings


class PreparationError(Exception):
    """A request that the directory of that name does not allow."""


def _request(taxa: list[str], lotus_only: bool) -> dict:
    return {
        "scope": {"taxa": taxa},
        "lotus": lotus.VERSION,
        "options": {"lotus_only": lotus_only},
    }


def _recorded_request(directory: Path, taxa: list[str], lotus_only: bool) -> dict | None:
    """The request that `directory` was started with, or None for a new directory.

    Without a taxon the caller names the inference only, and takes what was recorded. Anything
    the caller does give must agree with the record.
    """
    path = directory / settings.REQUEST
    if not path.exists():
        # A preparation that was interrupted while it wrote its request left the partial file.
        partial = settings.REQUEST + ".partial"
        if directory.exists() and any(p.name != partial for p in directory.iterdir()):
            raise PreparationError(
                f"{directory} exists and is not an inference directory; nothing was written"
            )
        return None
    recorded = settings.read_json(path)
    taxa = taxa or recorded["scope"]["taxa"]
    lotus_only = lotus_only or recorded["options"]["lotus_only"]
    if _request(taxa, lotus_only) != recorded:
        raise PreparationError(
            f"{directory} was prepared with another request, and nothing was written.\n"
            f"recorded: {recorded}\n"
            f"asked:    {_request(taxa, lotus_only)}\n"
            "Choose another name."
        )
    return recorded


def prepare(name: str, taxa: list[str], lotus_only: bool) -> Path:
    directory = settings.inferences_dir() / name
    request = _recorded_request(directory, taxa, lotus_only)
    if request is None:
        if not taxa:
            raise PreparationError(
                f"there is no inference '{name}'; name its scope with --taxon"
            )
        request = _request(taxa, lotus_only)
    elif (directory / settings.SETTINGS).exists():
        print(f"{directory} is already prepared")
        return directory

    data = lotus.read(settings.cache_dir())
    [taxon] = request["scope"]["taxa"]
    lineages, columns = scope.select(data.species, taxon)

    # Nothing is created before the scope is known to hold species.
    directory.mkdir(parents=True, exist_ok=True)
    settings.write_json(directory / settings.REQUEST, request)

    species_tree = scope.tree(lineages, columns)
    molecule_tree = scope.molecule_tree(data.reports)
    lotus_records = scope.records(data.reports, species_tree, molecule_tree)
    tables = {
        settings.SPECIES_TREE: species_tree,
        settings.MOLECULE_TREE: molecule_tree,
        settings.LOTUS_RECORDS: lotus_records,
        # The two headers are the LOTUS column names that earlier inferences were written with.
        settings.SPECIES_PAPER_COUNTS: scope.paper_counts(
            data.reports, "species", species_tree, "organism_taxonomy_09species"
        ),
        settings.MOLECULE_PAPER_COUNTS: scope.paper_counts(
            data.reports, "molecule", molecule_tree, "inchikey_2D"
        ),
    }
    for file_name, table in tables.items():
        table.write_csv(directory / file_name, separator="\t")

    counts = {
        "lotus_records": lotus_records.height,
        "species_leaves": scope.leaf_count(species_tree),
        "molecule_leaves": scope.leaf_count(molecule_tree),
    }
    settings.write_json(
        directory / settings.SETTINGS,
        {
            **request,
            "counts": counts,
            "epsilon": settings.epsilon_prior(*counts.values()),
        },
    )
    print(f"Prepared {directory}")
    return directory
