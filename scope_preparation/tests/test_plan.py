"""Drive `prepare --plan` on a small LOTUS table and metadata table.

`annotate` is replaced by a fake `uv` on the PATH that writes the plan the real one would.
"""

import csv
import gzip
import json
import os
import sys
from pathlib import Path

import pytest
from click.testing import CliRunner

from scope_preparation.cli import cli
from test_prepare import LOTUS_COLUMNS, LOTUS_NAME, PLANT, _record

ROSACEAE = [*PLANT, "Rosales", "Rosaceae"]


def _plant(species: str, organism: str = "") -> list[str]:
    genus = species.split()[0]
    return _record(
        [*ROSACEAE, "", genus, species], "AAAAAAAAAAAAAA", "Sterols", name=organism
    )


RECORDS = [
    _plant("Rosa canina"),
    _plant("Rosa canina", organism="Rosa lutetiana var. glabra"),
    _plant("Rosa damascena"),
    _plant("Prunus x yedoensis"),
    _plant("Prunus avium"),
    # An organism name that is also the name of another species.
    _plant("Rosa canina", organism="Prunus avium"),
    # One organism name that LOTUS maps to two species.
    _plant("Rubus idaeus", organism="Rubus vulgaris"),
    _plant("Rubus caesius", organism="Rubus vulgaris"),
    _record(
        [*PLANT, "Asterales", "Asteraceae", "", "Bellis", "Bellis perennis"],
        "BBBBBBBBBBBBBB",
        "Sterols",
    ),
]

# `uv run --frozen annotate ...`, run in the fake feature-probabilities directory. The files
# that the database already holds a run of are listed in the database file, one a line.
FAKE_UV = """#!{python}
import csv, sys
from pathlib import Path

arguments = sys.argv[1:]
with open("calls.txt", "a") as log:
    log.write(" ".join(arguments) + "\\n")
assert arguments[:3] == ["run", "--frozen", "annotate"], arguments
assert "--plan" in arguments and "--files-from-metadata" in arguments, arguments
option = lambda name: Path(arguments[arguments.index(name) + 1])
annotated = option("--db").read_text().split() if option("--db").exists() else []
with open(option("--metadata-csv"), newline="") as f:
    names = [row["filename"] for row in csv.DictReader(f, delimiter="\\t")]
present = [name for name in names if (option("--mzml-dir") / name).exists()]
print("filename\\tstatus")
for name in present:
    if name not in annotated:
        print(name + "\\tneeds_sirius")
for name in names:
    if name not in present:
        print(name + "\\tmissing")
"""


class Workspace:
    def __init__(self, root: Path):
        cache = root / "cache"
        cache.mkdir()
        with gzip.open(cache / LOTUS_NAME, "wt", newline="") as f:
            csv.writer(f).writerows([LOTUS_COLUMNS, *RECORDS])
        bin_dir = root / "bin"
        bin_dir.mkdir()
        uv = bin_dir / "uv"
        uv.write_text(FAKE_UV.format(python=sys.executable))
        uv.chmod(0o755)
        self.inferences = root / "inferences"
        self.features = root / "features"
        (self.features / "mzml").mkdir(parents=True)
        (self.features / "db").mkdir()
        self.metadata = self.features / "mzml" / "dbgi_massive_metadata_20260806.tsv"
        self.database = self.features / "db" / "database.duckdb"
        self.env = {
            "ACOL_CACHE_DIR": str(cache),
            "ACOL_INFERENCES_DIR": str(self.inferences),
            "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
        }

    def files(self, names: dict[str, str], missing: tuple[str, ...] = ()) -> None:
        """Write the metadata table and the mzML files: `names` maps a file to its taxon."""
        rows = [f"{file}\t{taxon}\t\n" for file, taxon in names.items()]
        self.metadata.write_text("filename\ttaxon_scientific_name\tcomment\n" + "".join(rows))
        for file in names:
            if file not in missing:
                (self.metadata.parent / file).touch()

    def prepare(self, *arguments: str):
        if arguments[1:] and "--taxon" in arguments:
            arguments = (*arguments, "--feature-probabilities", str(self.features))
        return CliRunner().invoke(cli, ["prepare", *arguments], env=self.env)

    def plan(self, taxon: str = "Rosaceae"):
        result = self.prepare("roses", "--taxon", taxon, "--plan")
        assert result.exit_code == 0, result.output
        return result.output

    def selected(self) -> list[str]:
        with open(self.inferences / "roses" / "metadata.tsv", newline="") as f:
            return [row["filename"] for row in csv.DictReader(f, delimiter="\t")]

    def dropped(self) -> dict[str, str]:
        with open(self.inferences / "roses" / "dropped_files.tsv", newline="") as f:
            return {row["filename"]: row["reason"] for row in csv.DictReader(f, delimiter="\t")}


@pytest.fixture
def workspace(tmp_path):
    return Workspace(tmp_path)


@pytest.mark.parametrize(
    "name",
    [
        # Genus and species words, and every rank below the species.
        "Rosa canina",
        "Rosa canina subsp. dumetorum",
        "Rosa canina var. andegavensis",
        "Rosa canina f. glabra",
        # Both spellings of a hybrid, whichever spelling LOTUS has.
        "Prunus × yedoensis",
        "Prunus x yedoensis",
        "Prunus yedoensis",
        "Rosa × damascena",
        "Rosa x damascena",
        "× Rosa damascena",
        # A LOTUS organism name that is mapped to another species.
        "Rosa lutetiana",
        # The species itself wins over the organism name that is mapped elsewhere.
        "Prunus avium",
    ],
)
def test_a_name_of_a_species_of_the_scope_selects_its_file(workspace, name):
    workspace.files({"run.mzML": name})

    workspace.plan()

    assert workspace.selected() == ["run.mzML"]
    assert workspace.dropped() == {}


@pytest.mark.parametrize(
    "name, reason",
    [
        ("Rosa gallica", "not in the taxonomy"),
        ("Rosa", "genus-only"),
        ("Rosa sp.", "genus-only"),
        ("Rosa 'Peace'", "genus-only"),
        ("Rubus vulgaris", "ambiguous"),
    ],
)
def test_a_file_without_one_species_is_dropped_with_its_reason(workspace, name, reason):
    workspace.files({"kept.mzML": "Rosa canina", "lost.mzML": name})

    output = workspace.plan()

    assert workspace.selected() == ["kept.mzML"]
    assert workspace.dropped() == {"lost.mzML": reason}
    assert f"1 {reason}" in output


def test_a_species_outside_the_scope_is_not_a_loss(workspace):
    workspace.files({"rose.mzML": "Rosa canina", "daisy.mzML": "Bellis perennis"})

    workspace.plan()

    assert workspace.selected() == ["rose.mzML"]
    assert workspace.dropped() == {}


def test_the_plan_counts_the_files_that_need_annotating(workspace):
    workspace.files(
        {
            "done.mzML": "Rosa canina",
            "new.mzML": "Rosa damascena",
            "newer.mzML": "Prunus avium",
            "gone.mzML": "Prunus avium",
            "lost.mzML": "Rosa",
        },
        missing=("gone.mzML",),
    )
    workspace.database.write_text("done.mzML\n")

    output = workspace.plan()

    assert "4 of 5 files" in output
    assert "2 files need annotating" in output
    assert workspace.dropped() == {
        "lost.mzML": "genus-only",
        "gone.mzML": "mzML missing from disk",
    }
    assert not any(word in output.lower() for word in ("hour", "minute", "estimate"))
    # A plan is not a preparation.
    assert not (workspace.inferences / "roses" / "settings.json").exists()


def test_the_scope_metadata_table_keeps_the_selected_rows_verbatim(workspace):
    workspace.files({"a.mzML": "Rosa canina"})
    header = 'filename\ttaxon_scientific_name\tcomment\r\n'
    kept = 'a.mzML\tRosa canina\t"two\nlines, and a \t tab" \r\n'
    other = "b.mzML\tBellis perennis\t  spaced  \r\n"
    last = "c.mzML\tPrunus avium\tno newline at the end"
    workspace.metadata.write_bytes((header + kept + other + last).encode())

    workspace.plan()

    table = workspace.inferences / "roses" / "metadata.tsv"
    assert table.read_bytes() == (header + kept + last).encode()


def test_the_overrides_are_recorded_and_the_name_alone_takes_them(workspace, tmp_path):
    workspace.files({"a.mzML": "Rosa canina"})
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    (elsewhere / "table.tsv").write_text(workspace.metadata.read_text())
    (elsewhere / "a.mzML").touch()
    database = elsewhere / "cluster.duckdb"
    database.write_text("a.mzML\n")

    result = workspace.prepare(
        "roses",
        "--taxon",
        "Rosaceae",
        "--plan",
        "--metadata",
        str(elsewhere / "table.tsv"),
        "--db",
        str(database),
    )

    assert result.exit_code == 0, result.output
    assert "0 files need annotating" in result.output
    request = json.loads((workspace.inferences / "roses" / "request.json").read_text())
    assert request["mass_spec"] == {
        "feature_probabilities": str(workspace.features),
        "metadata": str(elsewhere / "table.tsv"),
        "database": str(database),
    }
    resumed = workspace.prepare("roses", "--plan")
    assert resumed.exit_code == 0, resumed.output
    assert "0 files need annotating" in resumed.output
    # A full request with the default table differs from the record.
    other = workspace.prepare("roses", "--taxon", "Rosaceae", "--plan")
    assert other.exit_code != 0
    assert "another request" in other.output
    # So does one option that the name alone contradicts.
    other = workspace.prepare("roses", "--plan", "--db", str(workspace.database))
    assert other.exit_code != 0
    assert "another request" in other.output


def test_a_scope_without_matching_files_suggests_lotus_only(workspace):
    workspace.files({"a.mzML": "Bellis perennis", "b.mzML": "Rosa"})

    result = workspace.prepare("roses", "--taxon", "Rosaceae", "--plan")

    assert result.exit_code != 0
    assert "--lotus-only" in result.output
    assert not (workspace.inferences / "roses").exists()


def test_mass_spec_preparation_is_not_available_without_a_plan(workspace):
    workspace.files({"a.mzML": "Rosa canina"})
    workspace.plan()

    result = workspace.prepare("roses")

    assert result.exit_code != 0
    assert "not available yet" in result.output
    assert not (workspace.inferences / "roses" / "settings.json").exists()


@pytest.mark.parametrize("option", ["--plan", "--db=x"])
def test_a_lotus_only_inference_takes_no_mass_spec_option(workspace, option):
    result = workspace.prepare(
        "roses", "--taxon", "Rosaceae", "--lotus-only", option
    )

    assert result.exit_code != 0
    assert not (workspace.inferences / "roses").exists()


def test_a_failing_annotate_stops_with_its_message(workspace):
    workspace.files({"a.mzML": "Rosa canina"})
    # The fake cannot read a directory as a database.
    workspace.database.mkdir()

    result = workspace.prepare("roses", "--taxon", "Rosaceae", "--plan")

    assert result.exit_code != 0
    assert "IsADirectoryError" in result.output
