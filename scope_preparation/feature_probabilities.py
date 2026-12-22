"""The mass-spec side of a preparation: the scope's files and the calls to feature-probabilities.

feature-probabilities keeps its own uv environment, so its commands run as processes there.
"""

import csv
import subprocess
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from scope_preparation import matching, settings

FILENAME_COLUMN = "filename"
TAXON_COLUMN = "taxon_scientific_name"
MISSING = "mzML missing from disk"


class FeatureProbabilitiesError(Exception):
    """A metadata table or a feature-probabilities command that cannot be used."""


@dataclass(frozen=True)
class Selection:
    """The files of the metadata table that hold a species of the scope, and those lost."""

    header: str
    # (filename, taxon name, row as the source table writes it) of each selected file.
    rows: list[tuple[str, str, str]]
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
    rows, dropped = [], []
    for (cells, text), (name, found, reason) in zip(named, matched.iter_rows()):
        filename = cells[file_at].strip()
        if reason:
            dropped.append((filename, name, reason))
        elif found in wanted:
            rows.append((filename, name, text))
    return Selection(header_text, rows, dropped, len(named))


def _write_table(path: Path, selection: Selection) -> None:
    # The last row of the source may lack its line end, and is the last here too.
    with open(path, "w", encoding="utf-8", newline="") as out:
        out.write(selection.header)
        out.writelines(text for _, _, text in selection.rows)


def _annotate_plan(sources: dict, table: Path) -> list[tuple[str, str]]:
    """The (filename, status) rows of `annotate --plan`, which starts no SIRIUS."""
    repository = Path(sources["feature_probabilities"])
    if not repository.is_dir():
        raise FeatureProbabilitiesError(
            f"there is no feature-probabilities directory {repository}; "
            "name it with --feature-probabilities"
        )
    command = [
        *("uv", "run", "--frozen", "annotate"),
        *("--mzml-dir", str(Path(sources["metadata"]).parent)),
        *("--metadata-csv", str(table.resolve())),
        *("--db", sources["database"]),
        "--files-from-metadata",
        "--plan",
    ]
    done = subprocess.run(command, cwd=repository, capture_output=True, text=True)
    if done.returncode:
        raise FeatureProbabilitiesError(
            f"annotate --plan failed in {repository}:\n{done.stderr.strip()}"
        )
    [_, *rows] = csv.reader(done.stdout.splitlines(), delimiter="\t")
    return [(name, status) for name, status in rows]


def plan(directory: Path, sources: dict, selection: Selection) -> list[str]:
    """Write the scope's metadata table and the list of dropped files into `directory`,
    print what the preparation would annotate, and give those filenames.

    `sources` holds the `feature_probabilities`, `metadata` and `database` paths. Nothing
    is annotated and the database is not changed.
    """
    table = directory / ("metadata" + Path(sources["metadata"]).suffix.lower())
    _write_table(table, selection)
    statuses = _annotate_plan(sources, table)
    needed = [name for name, status in statuses if status == "needs_sirius"]

    taxa = {filename: taxon for filename, taxon, _ in selection.rows}
    dropped = selection.dropped + [
        (name, taxa[name], MISSING) for name, status in statuses if status == "missing"
    ]
    dropped_path = directory / settings.DROPPED_FILES
    with open(dropped_path, "w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow([FILENAME_COLUMN, TAXON_COLUMN, "reason"])
        writer.writerows(dropped)

    print(
        f"{len(selection.rows)} of {selection.total} files have a species of the scope; "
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
    return needed
