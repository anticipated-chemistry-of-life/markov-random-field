"""Write one inference directory, or finish one that was interrupted."""

from pathlib import Path

from scope_preparation import feature_probabilities, lotus, mass_spec, scope, settings


# The sources that a rerun by name of an unfinished inference may replace.
MOVABLE = ("feature_probabilities", "database")


class PreparationError(Exception):
    """A request that the directory of that name does not allow."""


def _requested_scope(taxa: list[str], everything: bool) -> dict | None:
    """The scope as it is recorded, or None when the caller names no scope. The order of the
    taxa and their repetitions do not make another scope."""
    if everything:
        return {"all": True}
    return {"taxa": sorted(set(taxa))} if taxa else None


def _request(
    scope: dict, lotus_only: bool, sources: dict[str, str], choices: dict
) -> dict:
    """`sources` holds the mass-spec paths that the caller gave, and `choices` the
    mass-spec options: `filter_by` and `max_log_ratio`.
    """
    request = {
        "scope": scope,
        "lotus": lotus.VERSION,
        "options": {"lotus_only": lotus_only},
    }
    if not lotus_only:
        request["options"] |= {
            "filter_by": mass_spec.DEFAULT_FILTER_BY,
            "max_log_ratio": None,
        } | choices
        request["mass_spec"] = settings.mass_spec_sources(sources)
    return request


def _recorded_request(
    directory: Path,
    asked: dict | None,
    lotus_only: bool,
    sources: dict[str, str],
    choices: dict,
) -> dict | None:
    """The request that `directory` was started with, or None for a new directory.

    Without a scope the caller names the inference only, and takes what was recorded. Anything
    the caller does give must agree with the record. An unfinished inference takes new MOVABLE
    paths this way: they say where the annotations are, not what the scope is.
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
    if asked is None:
        complete = (directory / settings.SETTINGS).exists()
        if not complete and "mass_spec" in recorded:
            moved = settings.mass_spec_sources(sources)
            recorded["mass_spec"] |= {k: moved[k] for k in MOVABLE if k in sources}
        asked = recorded["scope"]
        lotus_only = lotus_only or recorded["options"]["lotus_only"]
        sources = {**recorded.get("mass_spec", {}), **sources}
        options = recorded["options"]
        choices = {key: options[key] for key in options if key != "lotus_only"} | choices
    request = _request(asked, lotus_only, sources, choices)
    if request != recorded:
        raise PreparationError(
            f"{directory} was prepared with another request, and nothing was written.\n"
            f"recorded: {recorded}\n"
            f"asked:    {request}\n"
            "Choose another name."
        )
    return recorded


def prepare(
    name: str,
    taxa: list[str],
    everything: bool,
    lotus_only: bool,
    sources: dict[str, str],
    plan_only: bool,
    choices: dict,
    allow_missing: bool,
) -> Path:
    directory = settings.inference_dir(name)
    asked = _requested_scope(taxa, everything)
    request = _recorded_request(directory, asked, lotus_only, sources, choices)
    new = request is None
    if new:
        if asked is None:
            raise PreparationError(
                f"there is no inference '{name}'; name its scope with --taxon or --all"
            )
        request = _request(asked, lotus_only, sources, choices)
    lotus_only = request["options"]["lotus_only"]
    if lotus_only and (plan_only or allow_missing or sources or choices):
        raise PreparationError(
            "a LOTUS-only inference has no mass-spec data: it takes no --plan, "
            "--allow-missing, --feature-probabilities, --metadata, --db, --filter-by or "
            "--max-log-ratio"
        )
    if not new and (directory / settings.SETTINGS).exists():
        completed = settings.read_json(directory / settings.SETTINGS)
        if allow_missing and not completed.get("allow_missing"):
            raise PreparationError(
                f"{directory} was prepared without --allow-missing, and nothing was "
                "written. Choose another name."
            )
        print(f"{directory} is already prepared")
        return directory
    data = lotus.read(settings.cache_dir())
    selected = scope.select(data.species, request["scope"].get("taxa"))
    if not lotus_only:
        selection = feature_probabilities.select_files(
            Path(request["mass_spec"]["metadata"]),
            data.species,
            selected.lineages["species"],
        )
        if not selection.files:
            raise PreparationError(
                f"no file of {request['mass_spec']['metadata']} matches a species of "
                "the scope; pass --lotus-only to prepare without mass-spec data"
            )

    # Nothing is created before the scope is known to hold species.
    directory.mkdir(parents=True, exist_ok=True)
    settings.write_json(directory / settings.REQUEST, request)

    if not lotus_only:
        needed, missing = feature_probabilities.plan(
            directory, request["mass_spec"], selection
        )
        if plan_only:
            return directory
        left_out = feature_probabilities.annotate_scope(
            directory,
            request["mass_spec"],
            selection,
            needed,
            missing,
            allow_missing,
        )
        selection, kept_table = feature_probabilities.leave_out(
            directory, request["mass_spec"], selection, set(left_out)
        )
        if not selection.files:
            raise PreparationError(
                "every file of the scope is left out; to prepare without mass-spec data, "
                "give --lotus-only under another name"
            )

    species_tree = scope.species_tree(selected)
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

    mass_spec_results = {}
    if not lotus_only:
        mass_spec_results["calibration_model"] = mass_spec.write(
            directory,
            request["mass_spec"],
            selection,
            kept_table,
            request["options"],
        )
        mass_spec_results["allow_missing"] = allow_missing
        mass_spec_results["left_out"] = [
            {"filename": name, "reason": reason} for name, reason in left_out.items()
        ]
        if left_out:
            print(f"Left out {len(left_out)} files; they are in {settings.SETTINGS}")

    counts = {
        "lotus_records": lotus_records.height,
        "species_leaves": scope.leaf_count(species_tree),
        "molecule_leaves": scope.leaf_count(molecule_tree),
    }
    settings.write_json(
        directory / settings.SETTINGS,
        {
            **request,
            **mass_spec_results,
            "counts": counts,
            "epsilon": settings.epsilon_prior(*counts.values()),
        },
    )
    print(f"Prepared {directory}")
    return directory
