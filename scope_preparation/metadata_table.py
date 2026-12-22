"""Read the metadata table, and write the tables of the files that a scope takes from it."""

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple

import polars as pl

from scope_preparation import matching
from scope_preparation.feature_probabilities import FeatureProbabilitiesError

FILENAME_COLUMN = "filename"
TAXON_COLUMN = "taxon_scientific_name"


class ScopeFile(NamedTuple):
    filename: str
    # The name that the metadata table gives.
    taxon: str
    # The row as the source table writes it.
    text: str


@dataclass(frozen=True)
class ScopeFiles:
    """The files of the metadata table that hold a species of the scope, and those lost."""

    header: str
    files: list[ScopeFile]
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
) -> ScopeFiles:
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
            files.append(ScopeFile(filename, name, text))
    return ScopeFiles(header_text, files, dropped, len(named))


def write_table(path: Path, header: str, files: list[ScopeFile]) -> None:
    """Write a metadata table that names `files`, which are in the order of the source."""
    # The last row of the source may lack its line end, and is the last here too.
    with open(path, "w", encoding="utf-8", newline="") as out:
        out.write(header)
        out.writelines(file.text for file in files)
