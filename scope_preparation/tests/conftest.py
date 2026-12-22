"""A `prepare` command that reads a small LOTUS table instead of the downloaded one."""

import csv
import gzip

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

        def run(*arguments: str):
            return CliRunner().invoke(cli, ["prepare", *arguments], env=env)

        run.root = tmp_path / "inferences"
        return run

    return make
