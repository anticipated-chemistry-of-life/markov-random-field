"""Drive `annotate-posterior` on a prepared inference with one launch, and read its table."""

import csv
import json

import pytest

from conftest import PLANT, lotus_record

FAMILY = [*PLANT, "Rosales", "Rosaceae"]
# LOTUS gives this species two tribes, the later one first in the alphabet.
CANINA = [*FAMILY, "Roseae", "Rosa", "Rosa canina"]
CANINA_AGAIN = [*FAMILY, "Aroseae", "Rosa", "Rosa canina"]
AVIUM = [*FAMILY, "", "Prunus", "Prunus avium"]

RECORDS = [
    lotus_record(CANINA, "AAAAAAAAAAAAAA", "Sterols", smiles="CCO"),
    # The same molecule in another class and with another SMILES.
    lotus_record(CANINA_AGAIN, "AAAAAAAAAAAAAA", "Cyclic peptides", smiles="CCN"),
    lotus_record(AVIUM, "BBBBBBBBBBBBBB", "Cyclic peptides", smiles="CCC"),
]

COLUMNS = [
    "position",
    "Y_state",
    "fraction_of_one",
    "organism_taxonomy_01domain",
    "organism_taxonomy_02kingdom",
    "organism_taxonomy_03phylum",
    "organism_taxonomy_04class",
    "organism_taxonomy_05order",
    "organism_taxonomy_06family",
    "organism_taxonomy_07tribe",
    "organism_taxonomy_08genus",
    "species",
    "molecules",
    "smiles",
    "structure_taxonomy_npclassifier_01pathway",
    "structure_taxonomy_npclassifier_02superclass",
    "structure_taxonomy_npclassifier_03class",
    "already_in_lotus",
]

POSTERIOR = """position\tY_state\tspecies\tmolecules\tfraction_of_one
0\t1\tRosa_canina\tAAAAAAAAAAAAAA\t0.81
1\t1\tRosa_canina\tBBBBBBBBBBBBBB\t0.8
2\t0\tPrunus_avium\tAAAAAAAAAAAAAA\t0
3\t1\tPrunus_avium\tBBBBBBBBBBBBBB\t1
4\t1\tPrunus_avium\tAAAAAAAAAAAAAA\t0.9
"""


@pytest.fixture
def inference(lotus_prepare):
    """A prepared inference with the launch `pilot`, which has no posterior yet."""
    run = lotus_prepare(RECORDS)
    result = run("rosaceae", "--taxon", "Rosaceae", "--lotus-only")
    assert result.exit_code == 0, result.output
    (run.root / "rosaceae" / "launches" / "pilot").mkdir(parents=True)

    def annotate(*arguments: str):
        return run.command("annotate-posterior", *arguments)

    annotate.directory = run.root / "rosaceae"
    annotate.launch = run.root / "rosaceae" / "launches" / "pilot"
    return annotate


def test_the_pairs_above_the_threshold_are_annotated_next_to_the_posterior(inference):
    (inference.launch / "acol_Y_posterior.tsv").write_text(POSTERIOR)

    result = inference("rosaceae", "--launch", "pilot")

    assert result.exit_code == 0, result.output
    with open(inference.launch / "acol_Y_posterior_annotated.tsv", newline="") as f:
        header, *rows = csv.reader(f, delimiter="\t")
    assert header == COLUMNS
    plant = ["Eukaryota", "Plantae", "Streptophyta", "Magnoliopsida", "Rosales", "Rosaceae"]
    peptide = ["Alkaloids", "Peptide_alkaloids", "Cyclic_peptides"]
    # A species and a molecule keep the lineage and the SMILES of their first LOTUS row.
    sterol = ["Terpenoids", "Steroids", "Sterols"]
    assert rows == [
        ["3", "1", "1.0", *plant, "", "Prunus", "Prunus_avium", "BBBBBBBBBBBBBB",
         "CCC", *peptide, "true"],
        ["4", "1", "0.9", *plant, "", "Prunus", "Prunus_avium", "AAAAAAAAAAAAAA",
         "CCO", *sterol, "false"],
        ["0", "1", "0.81", *plant, "Roseae", "Rosa", "Rosa_canina", "AAAAAAAAAAAAAA",
         "CCO", *sterol, "true"],
    ]  # fmt: skip


@pytest.mark.parametrize(
    ("launch", "message"),
    [("pilot", "has no acol_Y_posterior.tsv"), ("final", "there is no launch 'final'")],
)
def test_a_launch_without_a_posterior_is_named(inference, launch, message):
    result = inference("rosaceae", "--launch", launch)

    assert result.exit_code != 0
    assert message in result.output
    assert not list(inference.directory.rglob("*_annotated.tsv"))


def test_an_inference_of_another_lotus_version_is_not_annotated(inference):
    (inference.launch / "acol_Y_posterior.tsv").write_text(POSTERIOR)
    path = inference.directory / "settings.json"
    recorded = json.loads(path.read_text())
    recorded["lotus"] = {"zenodo_record": "1", "file": "older.csv.gz"}
    path.write_text(json.dumps(recorded))

    result = inference("rosaceae", "--launch", "pilot")

    assert result.exit_code != 0
    assert "older.csv.gz" in result.output
    assert not (inference.launch / "acol_Y_posterior_annotated.tsv").exists()
