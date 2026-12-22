"""The mass-spec side of a preparation: the scope's files and the calls to feature-probabilities.

feature-probabilities keeps its own uv environment, so its commands run as processes there.
"""

import csv
import json
import os
import subprocess
import sys
import tempfile
import time
from collections import Counter
from dataclasses import dataclass, replace
from pathlib import Path
from typing import NamedTuple

import polars as pl

from scope_preparation import matching, settings

FILENAME_COLUMN = "filename"
TAXON_COLUMN = "taxon_scientific_name"
MISSING = "mzML missing from disk"
FAILED = "SIRIUS annotation failed"
# How the summary of `annotate` begins, which it prints when it has been through every file.
BATCH_SUMMARY = "annotate: processed "


class FeatureProbabilitiesError(Exception):
    """A metadata table or a feature-probabilities command that cannot be used."""


class SelectedFile(NamedTuple):
    filename: str
    # The name that the metadata table gives, and the species that it was matched to.
    taxon: str
    species: str
    # The row as the source table writes it.
    text: str


@dataclass(frozen=True)
class Selection:
    """The files of the metadata table that hold a species of the scope, and those lost."""

    header: str
    files: list[SelectedFile]
    # (filename, taxon name, reason) of each file without a species.
    dropped: list[tuple[str, str, str]]
    # How many files the source table names.
    total: int


def _records(path: Path) -> list[tuple[list[str], str]]:
    """The records of a metadata table: their cells, and the text that they were read from.

    A quoted cell can span lines, so a record is not always one line. The delimiter follows
    the suffix, as `annotate` reads it.
    """
    delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
    consumed: list[str] = []

    def lines(source):
        for line in source:
            consumed.append(line)
            yield line

    records = []
    with open(path, encoding="utf-8-sig", newline="") as source:
        for cells in csv.reader(lines(source), delimiter=delimiter):
            # A blank line is no row.
            if cells:
                records.append((cells, "".join(consumed)))
            consumed.clear()
    return records


def select_files(
    metadata: Path, species: pl.DataFrame, scope_species: pl.Series
) -> Selection:
    """Match every file that `metadata` names, and keep those of a species of the scope.

    `species` is the whole species table. A file of a known species outside the scope is
    neither kept nor lost.
    """
    if not metadata.is_file():
        raise FeatureProbabilitiesError(f"there is no metadata table {metadata}")
    [(header, header_text), *records] = _records(metadata)
    absent = {FILENAME_COLUMN, TAXON_COLUMN} - set(header)
    if absent:
        raise FeatureProbabilitiesError(
            f"{metadata} has no column {', '.join(sorted(absent))}"
        )
    file_at, taxon_at = header.index(FILENAME_COLUMN), header.index(TAXON_COLUMN)
    # A row with a blank filename names no file.
    named = [
        (cells, text)
        for cells, text in records
        if len(cells) > file_at and cells[file_at].strip()
    ]
    taxa = [cells[taxon_at] if len(cells) > taxon_at else "" for cells, _ in named]
    matched = matching.match(pl.Series(taxa, dtype=pl.String), species)

    wanted = set(scope_species)
    files, dropped = [], []
    for (cells, text), (name, found, reason) in zip(named, matched.iter_rows()):
        filename = cells[file_at].strip()
        if reason:
            dropped.append((filename, name, reason))
        elif found in wanted:
            files.append(SelectedFile(filename, name, found, text))
    return Selection(header_text, files, dropped, len(named))


def write_table(path: Path, header: str, files: list[SelectedFile]) -> None:
    """Write a metadata table that names `files`, which are in the order of the source."""
    # The last row of the source may lack its line end, and is the last here too.
    with open(path, "w", encoding="utf-8", newline="") as out:
        out.write(header)
        out.writelines(file.text for file in files)


def scope_table(directory: Path, sources: dict) -> Path:
    """Where the metadata table of the scope's files lies in an inference directory."""
    return directory / ("metadata" + Path(sources["metadata"]).suffix.lower())


def _command(sources: dict, name: str, table: Path, *options: str) -> list[str]:
    """The command `name` of feature-probabilities on the files that `table` names."""
    return [
        *("uv", "run", "--frozen", name),
        *("--mzml-dir", str(Path(sources["metadata"]).parent)),
        *("--metadata-csv", str(table)),
        *("--db", sources["database"]),
        *options,
    ]


def annotate_command(sources: dict, table: Path) -> list[str]:
    return _command(sources, "annotate", table, "--files-from-metadata")


def _repository(sources: dict) -> Path:
    repository = Path(sources["feature_probabilities"])
    if not repository.is_dir():
        raise FeatureProbabilitiesError(
            f"there is no feature-probabilities directory {repository}; "
            "name it with --feature-probabilities"
        )
    return repository


def _output_of(sources: dict, command: list[str]) -> str:
    """Run a command of feature-probabilities and give what it writes to stdout."""
    repository = _repository(sources)
    done = subprocess.run(command, cwd=repository, capture_output=True, text=True)
    if done.returncode:
        raise FeatureProbabilitiesError(
            f"{' '.join(command[3:])} failed in {repository}:\n{done.stderr.strip()}"
        )
    return done.stdout


def _annotate_plan(sources: dict, table: Path) -> list[tuple[str, str]]:
    """The (filename, status) rows of `annotate --plan`, which starts no SIRIUS."""
    command = [*annotate_command(sources, table.resolve()), "--plan"]
    [_, *rows] = csv.reader(_output_of(sources, command).splitlines(), delimiter="\t")
    return [(name, status) for name, status in rows]


def annotate(sources: dict, table: Path) -> None:
    """Annotate the files that `table` names. This starts SIRIUS and can take hours.

    The command may fail on single files and go on. It exits non-zero then, as it does when
    it cannot work at all, so its status does not tell the two apart. Only a command that went
    through its whole batch prints the summary, and without one this raises.
    """
    repository = _repository(sources)
    command = annotate_command(sources, table.resolve())
    # A file and not a pipe: SIRIUS inherits stdout, and would hold a pipe open if it
    # outlived `annotate`.
    with tempfile.NamedTemporaryFile(prefix="annotate-") as log:
        with open(log.name, encoding="utf-8", errors="replace") as output:
            process = subprocess.Popen(
                command,
                cwd=repository,
                stdout=log,
                env={**os.environ, "PYTHONUNBUFFERED": "1"},
            )
            try:
                running = True
                while running:
                    running = process.poll() is None
                    sys.stdout.write(output.read())
                    sys.stdout.flush()
                    if running:
                        time.sleep(0.2)
            except BaseException:
                process.kill()
                raise
            output.seek(0)
            finished = any(line.startswith(BATCH_SUMMARY) for line in output)
    if process.returncode and not finished:
        raise FeatureProbabilitiesError(
            f"annotate stopped with status {process.returncode} before the end of its "
            "batch; see its output above. This is not a failure of single files, so "
            "--allow-missing does not pass over it. The runs that it finished are kept. "
            "Fix the cause and prepare this inference again by its name."
        )


def export_scores(sources: dict, table: Path, output: Path) -> dict:
    """Write the scores of the files that `table` names to `output`, and give the report
    of `export-scores`. A file without a SIRIUS run makes it fail.
    """
    command = _command(
        sources, "export-scores", table.resolve(), "--output", str(output.resolve())
    )
    return json.loads(_output_of(sources, command))


def _write_dropped(
    directory: Path, selection: Selection, left_out: dict[str, str]
) -> list[tuple[str, str, str]]:
    """List the files without a species and those of the scope that are `left_out`, which
    maps a filename to its reason. Gives the rows of the list.
    """
    taxa = {file.filename: file.taxon for file in selection.files}
    dropped = selection.dropped + [
        (name, taxa[name], reason) for name, reason in left_out.items()
    ]
    path = directory / settings.DROPPED_FILES
    with open(path, "w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow([FILENAME_COLUMN, TAXON_COLUMN, "reason"])
        writer.writerows(dropped)
    return dropped


def plan(
    directory: Path, sources: dict, selection: Selection
) -> tuple[list[str], list[str]]:
    """Write the scope's metadata table and the list of dropped files into `directory`,
    print what the preparation would annotate, and give those filenames and the names of
    the files that are missing from disk.

    `sources` holds the `feature_probabilities`, `metadata` and `database` paths. Nothing
    is annotated and the database is not changed.
    """
    table = scope_table(directory, sources)
    write_table(table, selection.header, selection.files)
    statuses = _annotate_plan(sources, table)
    needed = [name for name, status in statuses if status == "needs_sirius"]

    missing = [name for name, status in statuses if status == "missing"]
    dropped = _write_dropped(directory, selection, dict.fromkeys(missing, MISSING))
    dropped_path = directory / settings.DROPPED_FILES

    print(
        f"{len(selection.files)} of {selection.total} files have a species of the scope; "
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
        f"they are listed in {dropped_path}"
    )
    print(f"{len(needed)} files need annotating")
    return needed, missing


def leave_out(
    directory: Path, sources: dict, selection: Selection, names: set[str]
) -> tuple[Selection, Path]:
    """`selection` without the files `names`, and the metadata table of what is left."""
    table = scope_table(directory, sources)
    if not names:
        return selection, table
    kept = [file for file in selection.files if file.filename not in names]
    table = table.with_name("metadata_kept" + table.suffix)
    write_table(table, selection.header, kept)
    return replace(selection, files=kept), table


def _without_run_message(files: dict[str, str]) -> str:
    listed = "".join(f"\n  {name} ({reason})" for name, reason in files.items())
    return (
        f"{len(files)} files of the scope cannot be used:{listed}\n"
        "Fix the cause and prepare this inference again by its name, which annotates only "
        "what is still without a SIRIUS run, or pass --allow-missing to go on without them."
    )


def annotate_scope(
    directory: Path,
    sources: dict,
    selection: Selection,
    needed: list[str],
    missing: list[str],
    allow_missing: bool,
) -> dict[str, str]:
    """Annotate what `plan` found `needed`, and give the files of the scope that are left
    without a SIRIUS run, each with its reason. Without `allow_missing` there is none: this
    raises and names them.

    With `allow_missing`, a file that SIRIUS already failed on is not tried again.
    """
    left_out = dict.fromkeys(missing, MISSING)
    # Stop before hours of SIRIUS while a file can still be put back.
    if left_out and not allow_missing:
        raise FeatureProbabilitiesError(_without_run_message(left_out))

    record = directory / settings.FAILED_FILES
    failed_before = set()
    if allow_missing and record.exists():
        failed_before = set(settings.read_json(record)["files"]) & set(needed)
    if set(needed) - failed_before:
        _, table = leave_out(directory, sources, selection, failed_before)
        annotate(sources, table)
        statuses = _annotate_plan(sources, scope_table(directory, sources))
        needed = [name for name, status in statuses if status == "needs_sirius"]
        missing = [name for name, status in statuses if status == "missing"]
        settings.write_json(record, {"files": needed})

    left_out = dict.fromkeys(needed, FAILED) | dict.fromkeys(missing, MISSING)
    if left_out and not allow_missing:
        raise FeatureProbabilitiesError(_without_run_message(left_out))
    _write_dropped(directory, selection, left_out)
    return left_out
