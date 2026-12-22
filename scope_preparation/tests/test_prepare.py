"""Drive `prepare` on a small LOTUS table and read back the directory it writes."""

import csv
import gzip
import json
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
]

PLANT = ["Eukaryota", "Plantae", "Streptophyta", "Magnoliopsida"]
ROSA = [*PLANT, "Rosales", "Rosaceae", "Roseae", "Rosa", "Rosa canina"]
PRUNUS = [*PLANT, "Rosales", "Rosaceae", "NA", "Prunus", "Prunus avium"]
# A record that names the genus only.
ROSA_SP = [*PLANT, "Rosales", "Rosaceae", "Roseae", "Rosa", ""]
# One genus name in two kingdoms.
SKELETONWEED = [
    *PLANT,
    "Asterales",
    "Asteraceae",
    "Cichorieae",
    "Chondrilla",
    "Chondrilla juncea",
]
SPONGE = [
    "Eukaryota",
    "Animalia",
    "Porifera",
    "Demospongiae",
    "Chondrillida",
    "Chondrillidae",
    "",
    "Chondrilla",
    "Chondrilla nucula",
]


def _record(organism: list[str], molecule: str, npc: str, name: str = "") -> list[str]:
    pathway = "Terpenoids" if npc == "Sterols" else "Alkaloids"
    return [
        f"{molecule}-ABCDEFGHIJ-N",
        pathway,
        "Steroids" if npc == "Sterols" else "Peptide alkaloids",
        npc,
        name or organism[-1] or organism[-2],
        *organism,
        "10.1/x",
    ]


RECORDS = [
    _record(ROSA, "AAAAAAAAAAAAAA", "Sterols"),
    _record(ROSA, "AAAAAAAAAAAAAA", "Sterols", name="Rosa lutetiana"),
    _record(ROSA, "BBBBBBBBBBBBBB", "Sterols"),
    _record(PRUNUS, "AAAAAAAAAAAAAA", "Sterols"),
    _record(ROSA_SP, "CCCCCCCCCCCCCC", "Cyclic peptides"),
    _record(SKELETONWEED, "BBBBBBBBBBBBBB", "Sterols"),
    _record(SPONGE, "DDDDDDDDDDDDDD", "Cyclic peptides"),
]

DATA_FILES = [
    "species.tsv",
    "molecules.tsv",
    "lotus.tsv",
    "species_paper_counts.tsv",
    "molecules_paper_counts.tsv",
]


@pytest.fixture
def prepare(tmp_path):
    cache = tmp_path / "cache"
    cache.mkdir()
    with gzip.open(cache / LOTUS_NAME, "wt", newline="") as f:
        csv.writer(f).writerows([LOTUS_COLUMNS, *RECORDS])
    env = {
        "ACOL_CACHE_DIR": str(cache),
        "ACOL_INFERENCES_DIR": str(tmp_path / "inferences"),
    }

    def run(*arguments: str):
        return CliRunner().invoke(cli, ["prepare", *arguments], env=env)

    run.root = tmp_path / "inferences"
    return run


def _contents(directory: Path) -> dict[str, bytes]:
    return {path.name: path.read_bytes() for path in directory.iterdir()}


def _lines(path: Path) -> list[str]:
    return path.read_text().splitlines()


def _children(tree: Path) -> set[str]:
    return {line.split("\t")[0] for line in _lines(tree)[1:]}


def _rosaceae(prepare, name: str = "rosaceae"):
    result = prepare(name, "--taxon", "Rosaceae", "--lotus-only")
    assert result.exit_code == 0, result.output
    return prepare.root / name


def test_a_family_gets_its_own_species_tree_counts_and_records(prepare):
    out = _rosaceae(prepare)

    # The family is the only root. A record that names a genus only adds no leaf.
    assert _lines(out / "species.tsv") == [
        "child\tparent\tbranch_length",
        "Prunus\tRosaceae\t0.5",
        "Prunus_avium\tPrunus\t0.5",
        "Rosa\tRoseae\t0.5",
        "Rosa_canina\tRosa\t0.5",
        "Roseae\tRosaceae\t0.5",
    ]
    assert _lines(out / "species_paper_counts.tsv") == [
        "organism_taxonomy_09species\tcount",
        "Rosa_canina\t3",
        "Prunus_avium\t1",
    ]
    assert _lines(out / "lotus.tsv") == [
        "species\tmolecules",
        "Prunus_avium\tAAAAAAAAAAAAAA",
        "Rosa_canina\tAAAAAAAAAAAAAA",
        "Rosa_canina\tBBBBBBBBBBBBBB",
    ]


def test_the_molecule_tree_and_its_paper_counts_cover_all_of_lotus(prepare):
    out = _rosaceae(prepare)

    assert _children(out / "molecules.tsv") == {
        "Steroids",
        "Sterols",
        "Peptide_alkaloids",
        "Cyclic_peptides",
        "AAAAAAAAAAAAAA",
        "BBBBBBBBBBBBBB",
        "CCCCCCCCCCCCCC",
        "DDDDDDDDDDDDDD",
    }
    assert _lines(out / "molecules_paper_counts.tsv") == [
        "inchikey_2D\tcount",
        "AAAAAAAAAAAAAA\t3",
        "BBBBBBBBBBBBBB\t2",
        "CCCCCCCCCCCCCC\t1",
        "DDDDDDDDDDDDDD\t1",
    ]


def test_the_settings_record_the_scope_and_the_prior_derived_from_it(prepare):
    out = _rosaceae(prepare)

    settings = json.loads((out / "settings.json").read_text())
    assert settings["scope"] == {"taxa": ["Rosaceae"]}
    assert settings["lotus"] == {
        "zenodo_record": "19360665",
        "file": "260413_frozen_metadata.csv.gz",
    }
    assert settings["options"] == {"lotus_only": True}
    # 3 records, 2 species leaves, 4 molecule leaves: the mean is 0.03 * 3 / 8.
    assert settings["epsilon"]["prior_alpha"] == 4
    assert settings["epsilon"]["prior_beta"] == pytest.approx(4 / 0.01125)
    assert settings["epsilon"]["start"] == pytest.approx(0.01125)


def test_a_genus_name_shared_between_kingdoms_stays_in_its_own_family(prepare):
    result = prepare("daisies", "--taxon", "Asteraceae", "--lotus-only")

    assert result.exit_code == 0, result.output
    out = prepare.root / "daisies"
    assert _children(out / "species.tsv") == {
        "Cichorieae",
        "Chondrilla",
        "Chondrilla_juncea",
    }
    assert _lines(out / "lotus.tsv")[1:] == ["Chondrilla_juncea\tBBBBBBBBBBBBBB"]


def test_an_unknown_taxon_stops_and_leaves_nothing(prepare):
    result = prepare("typo", "--taxon", "Rosacea", "--lotus-only")

    assert result.exit_code != 0
    assert "unknown taxon 'Rosacea'" in result.output
    assert not (prepare.root / "typo").exists()


def test_a_species_is_not_yet_a_scope(prepare):
    result = prepare("dog-rose", "--taxon", "Rosa canina", "--lotus-only")

    assert result.exit_code != 0
    assert "above the species rank" in result.output


def test_several_taxa_are_not_yet_a_scope(prepare):
    result = prepare("two", "--taxon", "Rosa", "--taxon", "Prunus", "--lotus-only")

    assert result.exit_code != 0
    assert "one --taxon" in result.output
    assert not (prepare.root / "two").exists()


def test_mass_spec_preparation_asks_for_lotus_only(prepare):
    result = prepare("rosaceae", "--taxon", "Rosaceae")

    assert result.exit_code != 0
    assert "--lotus-only" in result.output
    assert not (prepare.root / "rosaceae").exists()


def test_the_name_alone_finishes_an_interrupted_preparation(prepare):
    out = _rosaceae(prepare)
    complete = _contents(out)
    # What an interruption leaves: no settings file and a half-written data file.
    (out / "settings.json").unlink()
    (out / "lotus.tsv").write_text("species\tmol")
    (out / "species.tsv").unlink()

    result = prepare("rosaceae")

    assert result.exit_code == 0, result.output
    assert _contents(out) == complete


def test_the_name_alone_leaves_a_complete_inference_as_it_is(prepare):
    out = _rosaceae(prepare)
    (out / "lotus.tsv").write_text("edited by hand\n")
    before = _contents(out)

    result = prepare("rosaceae")

    assert result.exit_code == 0, result.output
    assert _contents(out) == before


@pytest.mark.parametrize("complete", [True, False])
def test_the_same_name_with_another_scope_is_refused(prepare, complete):
    out = _rosaceae(prepare)
    if not complete:
        (out / "settings.json").unlink()
    before = _contents(out)

    result = prepare("rosaceae", "--taxon", "Asteraceae", "--lotus-only")

    assert result.exit_code != 0
    assert "Rosaceae" in result.output
    assert _contents(out) == before


def test_a_directory_that_is_not_an_inference_is_not_overwritten(prepare):
    out = prepare.root / "mine"
    out.mkdir(parents=True)
    (out / "species.tsv").write_text("my own tree\n")

    result = prepare("mine", "--taxon", "Rosaceae", "--lotus-only")

    assert result.exit_code != 0
    assert _contents(out) == {"species.tsv": b"my own tree\n"}


def test_identical_inputs_give_identical_files(prepare):
    first = _rosaceae(prepare, "first")
    second = _rosaceae(prepare, "second")

    assert set(_contents(first)) >= {*DATA_FILES, "settings.json"}
    assert _contents(first) == _contents(second)
