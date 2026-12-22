"""Annotate the files of a scope, and leave out those that stay without a SIRIUS run."""

import csv
from collections import Counter
from dataclasses import dataclass, replace
from pathlib import Path

from scope_preparation import feature_probabilities, matching, settings
from scope_preparation.feature_probabilities import FeatureProbabilitiesError
from scope_preparation.metadata_table import (
    FILENAME_COLUMN,
    TAXON_COLUMN,
    ScopeFiles,
    write_table,
)

MISSING = "mzML missing from disk"
FAILED = "SIRIUS annotation failed"


@dataclass(frozen=True)
class Batch:
    """The files of a scope that one preparation works on."""

    directory: Path
    sources: settings.Sources
    scope_files: ScopeFiles

    def table(self) -> Path:
        """Where the metadata table of the scope's files lies."""
        return self.directory / ("metadata" + Path(self.sources.metadata).suffix.lower())


def remove_files(directory: Path, forget_failures: bool) -> None:
    """Remove the files that an earlier request left in an unfinished inference directory.

    `forget_failures` also removes the record of the files that SIRIUS failed on.
    """
    names = ["metadata.*", "metadata_kept.*", settings.DROPPED_FILES,
             settings.FILES_TO_ANNOTATE, settings.MS_DATA]
    if forget_failures:
        names.append(settings.FAILED_FILES)
    for name in names:
        for path in directory.glob(name):
            path.unlink()


def _write_dropped(batch: Batch, left_out: dict[str, str]) -> list[tuple[str, str, str]]:
    """List the files without a species and those of the scope that are `left_out`, which
    maps a filename to its reason. Gives the rows of the list.
    """
    taxa = {file.filename: file.taxon for file in batch.scope_files.files}
    dropped = batch.scope_files.dropped + [
        (name, taxa[name], reason) for name, reason in left_out.items()
    ]
    path = batch.directory / settings.DROPPED_FILES
    with open(path, "w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow([FILENAME_COLUMN, TAXON_COLUMN, "reason"])
        writer.writerows(dropped)
    return dropped


def write_plan(batch: Batch) -> tuple[list[str], list[str]]:
    """Write the scope's metadata table, the list of dropped files and the list of files to
    annotate, print what the preparation would annotate, and give those filenames and the
    names of the files that are missing from disk.

    Nothing is annotated and the database is not changed.
    """
    table = batch.table()
    files = batch.scope_files.files
    write_table(table, batch.scope_files.header, files)
    needed, missing = feature_probabilities.annotate_plan(batch.sources, table)
    dropped = _write_dropped(batch, dict.fromkeys(missing, MISSING))
    listing = batch.directory / settings.FILES_TO_ANNOTATE
    listing.write_text("".join(f"{name}\n" for name in needed), encoding="utf-8")

    print(
        f"{len(files)} of {batch.scope_files.total} files have a species of the scope; "
        f"their rows are in {table}"
    )
    counts = Counter(reason for _, _, reason in dropped)
    reasons = (
        matching.NOT_IN_TAXONOMY,
        matching.GENUS_ONLY,
        matching.AMBIGUOUS,
        MISSING,
    )
    print(
        f"Dropped: {', '.join(f'{counts[reason]} {reason}' for reason in reasons)}; "
        f"they are listed in {batch.directory / settings.DROPPED_FILES}"
    )
    print(f"{len(needed)} files need annotating; their names are in {listing}")
    return needed, missing


def leave_out(batch: Batch, names: set[str]) -> tuple[ScopeFiles, Path]:
    """The scope's files without `names`, and the metadata table of what is left."""
    table = batch.table()
    if not names:
        return batch.scope_files, table
    kept = [file for file in batch.scope_files.files if file.filename not in names]
    table = table.with_name("metadata_kept" + table.suffix)
    write_table(table, batch.scope_files.header, kept)
    return replace(batch.scope_files, files=kept), table


def _without_run_message(files: dict[str, str]) -> str:
    listed = "".join(f"\n  {name} ({reason})" for name, reason in files.items())
    return (
        f"{len(files)} files of the scope cannot be used:{listed}\n"
        "Fix the cause and prepare this inference again by its name, which annotates only "
        "what is still without a SIRIUS run, or pass --allow-missing to go on without them."
    )


def annotate_scope(
    batch: Batch, needed: list[str], missing: list[str], allow_missing: bool
) -> dict[str, str]:
    """Annotate what `write_plan` found `needed`, and give the files of the scope that are
    left without a SIRIUS run, each with its reason. Without `allow_missing` there is none:
    this raises and names them.

    With `allow_missing`, a file that SIRIUS already failed on, with this database and this
    feature-probabilities directory, is not tried again.
    """
    left_out = dict.fromkeys(missing, MISSING)
    # Stop before hours of SIRIUS while a file can still be put back.
    if left_out and not allow_missing:
        raise FeatureProbabilitiesError(_without_run_message(left_out))

    record = batch.directory / settings.FAILED_FILES
    tried_with = {
        "database": batch.sources.database,
        "feature_probabilities": batch.sources.feature_probabilities,
    }
    failed_before = set()
    if allow_missing and record.exists():
        recorded = settings.read_json(record)
        if all(recorded.get(key) == value for key, value in tried_with.items()):
            failed_before = set(recorded["files"]) & set(needed)
    if failed_before:
        listed = "".join(f"\n  {name}" for name in needed if name in failed_before)
        print(
            f"{len(failed_before)} files are not tried again, because SIRIUS failed on "
            f"them before:{listed}\nTo try them again, delete {record} and rerun."
        )
    if set(needed) - failed_before:
        _, table = leave_out(batch, failed_before)
        feature_probabilities.annotate(batch.sources, table)
        needed, missing = feature_probabilities.annotate_plan(batch.sources, batch.table())
        settings.write_json(record, {**tried_with, "files": needed})

    left_out = dict.fromkeys(needed, FAILED) | dict.fromkeys(missing, MISSING)
    if left_out and not allow_missing:
        raise FeatureProbabilitiesError(_without_run_message(left_out))
    _write_dropped(batch, left_out)
    return left_out
