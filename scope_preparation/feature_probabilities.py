"""The mass-spec side of a preparation: the scope's files and the calls to feature-probabilities.

feature-probabilities keeps its own uv environment, so its commands run as processes there.
"""

import csv
import json
import os
import subprocess
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple

import polars as pl

from scope_preparation import matching, settings

FILENAME_COLUMN = "filename"
TAXON_COLUMN = "taxon_scientific_name"
MISSING = "mzML missing from disk"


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

    The command writes to the terminal of this process, so its output is seen as it comes.
    """
    repository = _repository(sources)
    sys.stdout.flush()
    done = subprocess.run(
        annotate_command(sources, table.resolve()),
        cwd=repository,
        env={**os.environ, "PYTHONUNBUFFERED": "1"},
    )
    if done.returncode:
        raise FeatureProbabilitiesError(
            f"annotate failed with status {done.returncode}; see its output above. The "
            "runs that it finished are kept. Prepare this inference again by its name."
        )


def export_scores(sources: dict, table: Path, output: Path) -> dict:
    """Write the scores of the files that `table` names to `output`, and give the report
    of `export-scores`. A file without a SIRIUS run makes it fail.
    """
    command = _command(
        sources, "export-scores", table.resolve(), "--output", str(output.resolve())
    )
    return json.loads(_output_of(sources, command))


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

    taxa = {file.filename: file.taxon for file in selection.files}
    missing = [name for name, status in statuses if status == "missing"]
    dropped = selection.dropped + [(name, taxa[name], MISSING) for name in missing]
    dropped_path = directory / settings.DROPPED_FILES
    with open(dropped_path, "w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow([FILENAME_COLUMN, TAXON_COLUMN, "reason"])
        writer.writerows(dropped)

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
