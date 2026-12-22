"""Write one inference directory, or finish one that was interrupted."""

from dataclasses import asdict, dataclass, replace
from pathlib import Path

import polars as pl

from scope_preparation import (
    lotus,
    mass_spec,
    metadata_table,
    scope,
    scope_annotation,
    settings,
)


class PreparationError(Exception):
    """A request that the directory of that name does not allow."""


@dataclass(frozen=True)
class Request:
    """What an inference is asked to hold, apart from the permissions of one run.

    As the caller gives it, None says that an option was not given, and so does False for
    `lotus_only`. As `completed` gives it, every option of the inference has its value.
    """

    scope: dict | None
    lotus_only: bool = False
    feature_probabilities: str | None = None
    metadata: str | None = None
    database: str | None = None
    filter_by: list[str] | None = None
    max_log_ratio: float | None = None

    def mass_spec_options(self) -> dict:
        """The options given that only mass-spec data takes."""
        return {
            key: value
            for key, value in asdict(self).items()
            if key not in ("scope", "lotus_only") and value is not None
        }

    def over(self, recorded: "Request") -> "Request":
        """`recorded`, with the options that this request gives in place of its own."""
        return replace(
            recorded,
            lotus_only=self.lotus_only or recorded.lotus_only,
            **self.mass_spec_options(),
        )

    def completed(self) -> "Request":
        """This request with the default of every option that it does not give."""
        if self.lotus_only:
            return Request(self.scope, lotus_only=True)
        sources = settings.Sources.resolve(
            self.feature_probabilities, self.metadata, self.database
        )
        return replace(
            self,
            **asdict(sources),
            filter_by=self.filter_by or mass_spec.DEFAULT_FILTER_BY,
        )

    def sources(self) -> settings.Sources:
        return settings.Sources(
            self.feature_probabilities, self.metadata, self.database
        )

    def record(self) -> dict:
        """The completed request as its directory writes it."""
        record = {
            "scope": self.scope,
            "lotus": lotus.VERSION,
            "options": {"lotus_only": self.lotus_only},
        }
        if not self.lotus_only:
            record["options"] |= {
                "filter_by": self.filter_by,
                "max_log_ratio": self.max_log_ratio,
            }
            record["mass_spec"] = asdict(self.sources())
        return record

    @classmethod
    def from_record(cls, record: dict) -> "Request":
        return cls(record["scope"], **record["options"], **record.get("mass_spec", {}))


def requested_scope(taxa: list[str], everything: bool) -> dict | None:
    """The scope as it is recorded, or None when the caller names no scope. The order of the
    taxa and their repetitions do not make another scope."""
    if everything:
        return {"all": True}
    return {"taxa": sorted(set(taxa))} if taxa else None


def _recorded(directory: Path) -> dict | None:
    """The record of the request that `directory` was started with, or None for a new one."""
    path = directory / settings.REQUEST
    if path.exists():
        return settings.read_json(path)
    # A preparation that was interrupted while it wrote its request left the partial file.
    partial = settings.REQUEST + ".partial"
    if directory.exists() and any(p.name != partial for p in directory.iterdir()):
        raise PreparationError(
            f"{directory} exists and is not an inference directory; nothing was written"
        )
    return None


def _effective_request(
    directory: Path, asked: Request, recorded: dict | None
) -> Request:
    """The completed request that this call prepares.

    A scope makes `asked` the full request, defaults included. Without one the record holds,
    but for the options that `asked` gives. An unfinished inference may change every option
    but its scope, and a finished one nothing.
    """
    if recorded is None:
        if asked.scope is None:
            raise PreparationError(
                f"there is no inference '{directory.name}'; "
                "name its scope with --taxon or --all"
            )
        return asked.completed()
    if asked.scope is None:
        asked = asked.over(Request.from_record(recorded))
    request = asked.completed()
    finished = (directory / settings.SETTINGS).exists()
    if request.scope != recorded["scope"] or (finished and request.record() != recorded):
        raise PreparationError(
            f"{directory} was prepared with another request, and nothing was written.\n"
            f"recorded: {recorded}\n"
            f"asked:    {request.record()}\n"
            "Choose another name."
        )
    return request


def _write_mass_spec(
    batch: scope_annotation.Batch,
    request: Request,
    species: pl.DataFrame,
    allow_missing: bool,
) -> dict | None:
    """Annotate the files of the batch and write their mass-spec file. Gives what the
    settings record of it.
    """
    needed, missing = scope_annotation.write_plan(batch)
    left_out = scope_annotation.annotate_scope(batch, needed, missing, allow_missing)
    kept, table = scope_annotation.leave_out(batch, set(left_out))
    if not kept.files:
        raise PreparationError(
            "every file of the scope is left out; to prepare without mass-spec data, "
            "give --lotus-only under another name"
        )
    model = mass_spec.write(
        batch.directory,
        batch.sources,
        table,
        species,
        request.filter_by,
        request.max_log_ratio,
    )
    if left_out:
        print(f"Left out {len(left_out)} files; they are in {settings.SETTINGS}")
    return {
        "calibration_model": model,
        "allow_missing": allow_missing,
        "left_out": [
            {"filename": name, "reason": reason} for name, reason in left_out.items()
        ],
    }


def prepare(name: str, asked: Request, plan_only: bool, allow_missing: bool) -> Path:
    """Write the inference directory `name`. `plan_only` and `allow_missing` hold for this
    run alone and are not remembered.
    """
    directory = settings.inference_dir(name)
    recorded = _recorded(directory)
    request = _effective_request(directory, asked, recorded)
    if request.lotus_only and (plan_only or allow_missing or asked.mass_spec_options()):
        raise PreparationError(
            "a LOTUS-only inference has no mass-spec data: it takes no --plan, "
            "--allow-missing, --feature-probabilities, --metadata, --db, --filter-by or "
            "--max-log-ratio"
        )
    if (directory / settings.SETTINGS).exists():
        completed = settings.read_json(directory / settings.SETTINGS)
        if allow_missing and not completed.get("allow_missing"):
            raise PreparationError(
                f"{directory} was prepared without --allow-missing, and nothing was "
                "written. Choose another name."
            )
        print(f"{directory} is already prepared")
        return directory
    data = lotus.read(settings.cache_dir())
    species_scope = scope.select(data.species, request.scope.get("taxa"))
    if not request.lotus_only:
        scope_files = metadata_table.select_files(
            Path(request.metadata), data.species, species_scope.lineages["species"]
        )
        if not scope_files.files:
            raise PreparationError(
                f"no file of {request.metadata} matches a species of "
                "the scope; pass --lotus-only to prepare without mass-spec data"
            )

    # Nothing is created before the scope is known to hold species.
    directory.mkdir(parents=True, exist_ok=True)
    if recorded is not None and request.record() != recorded:
        scope_annotation.remove_files(directory, forget_failures=request.lotus_only)
        mass_spec.remove_left_overs(directory)
    settings.write_json(directory / settings.REQUEST, request.record())

    mass_spec_results = {}
    if not request.lotus_only:
        batch = scope_annotation.Batch(directory, request.sources(), scope_files)
        if plan_only:
            scope_annotation.write_plan(batch)
            return directory
        mass_spec_results = _write_mass_spec(
            batch, request, data.species, allow_missing
        )

    species_tree = scope.species_tree(species_scope)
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
            **request.record(),
            **mass_spec_results,
            "counts": counts,
            "epsilon": settings.epsilon_prior(*counts.values()),
        },
    )
    print(f"Prepared {directory}")
    return directory
