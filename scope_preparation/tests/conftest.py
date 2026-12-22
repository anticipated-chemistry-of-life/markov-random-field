"""A small LOTUS table, metadata table and feature-probabilities directory to prepare from.

`annotate` and `export-scores` are replaced by a fake `uv` on the PATH.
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

LOTUS_NAME = "lotus-19360665-260413_frozen_metadata.csv.gz"
LOTUS_COLUMNS = [
    "structure_inchikey",
    "structure_taxonomy_npclassifier_01pathway",
    "structure_taxonomy_npclassifier_02superclass",
    "structure_taxonomy_npclassifier_03class",
    "organism_name",
    "organism_taxonomy_01domain",
    "organism_taxonomy_02kingdom",
    "organism_taxonomy_03phylum",
    "organism_taxonomy_04class",
    "organism_taxonomy_05order",
    "organism_taxonomy_06family",
    "organism_taxonomy_07tribe",
    "organism_taxonomy_08genus",
    "organism_taxonomy_09species",
    "reference_doi",
    "structure_smiles_2D",
]

PLANT = ["Eukaryota", "Plantae", "Streptophyta", "Magnoliopsida"]
def lotus_record(
    organism: list[str], molecule: str, npc: str, name: str = "", smiles: str = "C"
) -> list[str]:
    pathway = "Terpenoids" if npc == "Sterols" else "Alkaloids"
    return [
        f"{molecule}-ABCDEFGHIJ-N",
        pathway,
        "Steroids" if npc == "Sterols" else "Peptide alkaloids",
        npc,
        name or organism[-1] or organism[-2],
        *organism,
        "10.1/x",
        smiles,
    ]


ROSACEAE = [*PLANT, "Rosales", "Rosaceae"]


def _plant(species: str, organism: str = "") -> list[str]:
    genus = species.split()[0]
    return lotus_record(
        [*ROSACEAE, "", genus, species], "AAAAAAAAAAAAAA", "Sterols", name=organism
    )


RECORDS = [
    _plant("Rosa canina"),
    _plant("Rosa canina", organism="Rosa lutetiana"),
    _plant("Rosa canina", organism="Rosa magnifica var. magenta"),
    _plant("Rosa damascena"),
    _plant("Prunus x yedoensis"),
    _plant("Prunus avium"),
    _plant("Prunus padus"),
    # An organism name that is also the name of another species.
    _plant("Rosa canina", organism="Prunus avium"),
    # One organism name that LOTUS maps to two species.
    _plant("Rubus idaeus", organism="Rubus vulgaris"),
    _plant("Rubus caesius", organism="Rubus vulgaris"),
    lotus_record(
        [*PLANT, "Asterales", "Asteraceae", "", "Bellis", "Bellis perennis"],
        "BBBBBBBBBBBBBB",
        "Sterols",
    ),
]

# `uv run --frozen annotate|export-scores ...`, run in the fake feature-probabilities
# directory. The files that the database already holds a run of are listed in the database
# file, one a line. The content of an mzML file names its SIRIUS run, so two files with equal
# bytes share one run. `runs.json` there says what each run holds.
FAKE_UV = """#!{python}
import csv, json, os, signal, sys
from pathlib import Path

arguments = sys.argv[1:]
with open("calls.txt", "a") as log:
    log.write(" ".join(arguments) + "\\n")
assert arguments[:2] == ["run", "--frozen"], arguments
command = arguments[2]
assert command in ("annotate", "export-scores"), arguments
option = lambda name: Path(arguments[arguments.index(name) + 1])
annotated = option("--db").read_text().split() if option("--db").exists() else []
with open(option("--metadata-csv"), newline="") as f:
    delimiter = "\\t" if option("--metadata-csv").suffix == ".tsv" else ","
    taxa = {{row["filename"]: row["taxon_scientific_name"] for row in csv.DictReader(f, delimiter=delimiter)}}
names = list(taxa)
present = [name for name in names if (option("--mzml-dir") / name).exists()]
missing = [name for name in names if name not in present]


def kill_preparation(step):
    flag = Path("kill_at")
    if flag.exists() and flag.read_text() == step:
        flag.unlink()
        os.kill(os.getppid(), signal.SIGKILL)
        sys.exit(1)


if command == "annotate":
    assert "--files-from-metadata" in arguments, arguments
    if "--plan" in arguments:
        kill_preparation("plan")
        print("filename\\tstatus")
        for name in present:
            if name not in annotated:
                print(name + "\\tneeds_sirius")
        for name in missing:
            print(name + "\\tmissing")
        sys.exit()
    # A batch that stops before its first file: no login, a bad metadata row, ...
    if Path("annotate_refuses").exists():
        sys.exit("Error: " + Path("annotate_refuses").read_text())
    failing = Path("failing").read_text().split() if Path("failing").exists() else []
    failed = []
    for name in present:
        if name in annotated:
            continue
        with open("sirius.txt", "a") as log:
            log.write(name + "\\n")
        print("SIRIUS analyses", name, flush=True)
        if name in failing:
            failed.append(name)
            continue
        annotated.append(name)
        option("--db").write_text("\\n".join(annotated))
        kill_preparation("annotate")
        if Path("annotate_killed").exists():
            os.kill(os.getpid(), signal.SIGKILL)
    print(f"annotate: processed {{len(present) - len(failed)}} mzML file(s)")
    if failed:
        print(f"{{len(failed)}} file(s) FAILED:", *failed, sep="\\n  - ")
    sys.exit(3 if failed or missing else 0)

kill_preparation("export")
if Path("export_fails").exists() and Path("export_fails").read_text() in names:
    Path(option("--output")).write_text("species,extr")
    sys.exit("the export broke")
lost = [name for name in names if name not in annotated or name not in present]
if lost:
    sys.exit("no reusable SIRIUS run: " + ", ".join(lost))
runs = json.loads(Path("runs.json").read_text())
used = sorted({{(option("--mzml-dir") / name).read_text() for name in present}})
header = [
    "species", "extract_id", "run_id", "ionization_mode", "instrument_type",
    "extraction_method", "feature_id", "inchikey_2d", "log_correct_density",
    "log_incorrect_density",
]
rows = []
for run in used:
    content = runs[run]
    # `annotate` stored the species that its table gave.
    species = taxa[min(n for n in present if (option("--mzml-dir") / n).read_text() == run)]
    for feature, molecule, mode, instrument, method, correct, incorrect in content["rows"]:
        rows.append([species, content["extract"], run, mode, instrument, method,
                     feature, molecule, correct, incorrect])
# The order of `export-scores`.
rows.sort(key=lambda row: row[:3])
with open(option("--output"), "w", newline="") as f:
    csv.writer(f, lineterminator="\\n").writerows([header, *rows])
print(json.dumps({{
    "kde_model_id": 2,
    "kde_model_artifact_path": "models/newest.pkl",
    "rows": len(rows),
    "rows_without_densities": sum("" in row[-2:] for row in rows),
    "files_without_run": [],
}}))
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

    def run(self, run: str, rows: list[tuple], extract: str = "E1") -> None:
        """What the SIRIUS run `run` holds: rows of (feature, molecule, ionization mode,
        instrument type, extraction method, log correct density, log incorrect density).
        """
        path = self.features / "runs.json"
        runs = json.loads(path.read_text()) if path.exists() else {}
        runs[run] = {"extract": extract, "rows": rows}
        path.write_text(json.dumps(runs))

    def annotated(self, files: dict[str, tuple[str, str]]) -> None:
        """Write the table and mzML files of `files`, which maps a file to its taxon and
        its SIRIUS run, and record every file as annotated.
        """
        self.files({file: taxon for file, (taxon, _) in files.items()})
        for file, (_, run) in files.items():
            (self.metadata.parent / file).write_text(run)
        self.database.write_text("\n".join(files))

    def sirius_files(self) -> list[str]:
        """The files that SIRIUS was started on, in order."""
        path = self.features / "sirius.txt"
        return path.read_text().split() if path.exists() else []

    def calls(self) -> list[str]:
        """The commands run in feature-probabilities, `annotate --plan` apart."""
        lines = (self.features / "calls.txt").read_text().splitlines()
        return [line.split()[2] for line in lines if "--plan" not in line.split()]

    def prepare(self, *arguments: str):
        if "--taxon" in arguments and "--lotus-only" not in arguments:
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


@pytest.fixture
def lotus_prepare(tmp_path):
    """Make a `prepare` command over the LOTUS rows given to it."""

    def make(records: list[list[str]]):
        cache = tmp_path / "cache"
        cache.mkdir()
        with gzip.open(cache / LOTUS_NAME, "wt", newline="") as f:
            csv.writer(f).writerows([LOTUS_COLUMNS, *records])
        env = {
            "ACOL_CACHE_DIR": str(cache),
            "ACOL_INFERENCES_DIR": str(tmp_path / "inferences"),
        }

        def command(*arguments: str):
            return CliRunner().invoke(cli, list(arguments), env=env)

        def run(*arguments: str):
            return command("prepare", *arguments)

        run.command = command
        run.root = tmp_path / "inferences"
        return run

    return make
