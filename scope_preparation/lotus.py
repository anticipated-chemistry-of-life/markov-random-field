"""The only module that knows the LOTUS file. It downloads it and gives it in plain columns."""

import shutil
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import polars as pl

ZENODO_RECORD = "19360665"
FILE = "260413_frozen_metadata.csv.gz"
# What identifies the LOTUS version that an inference is prepared from.
VERSION = {"zenodo_record": ZENODO_RECORD, "file": FILE}

# The ranks above the species, from the root to the leaf.
RANKS = ["domain", "kingdom", "phylum", "class", "order", "family", "tribe", "genus"]
# The NPClassifier ranks and the molecule, the first 14 characters of its InChIKey.
MOLECULE_RANKS = ["pathway", "superclass", "npc_class", "molecule"]

_TAXON_COLUMNS = {
    f"organism_taxonomy_{number:02}{rank}": rank
    for number, rank in enumerate([*RANKS, "species"], start=1)
}
_MOLECULE_COLUMNS = {
    "structure_taxonomy_npclassifier_01pathway": "pathway",
    "structure_taxonomy_npclassifier_02superclass": "superclass",
    "structure_taxonomy_npclassifier_03class": "npc_class",
}

# pandas' default NA tokens. Polars only reads an empty field as null unless told otherwise.
_NA_VALUES = [
    "",
    "#N/A",
    "#N/A N/A",
    "#NA",
    "-1.#IND",
    "-1.#QNAN",
    "-NaN",
    "-nan",
    "1.#IND",
    "1.#QNAN",
    "<NA>",
    "N/A",
    "NA",
    "NULL",
    "NaN",
    "None",
    "n/a",
    "nan",
    "null",
]


@dataclass(frozen=True)
class Lotus:
    # The species table: one row per species and lineage, in the columns RANKS and `species`.
    # `names` lists the organism names that LOTUS maps to that species. A species that LOTUS
    # places in two lineages has two rows.
    species: pl.DataFrame
    # One row per LOTUS row: `species` (null for an organism known above that rank only) and
    # the MOLECULE_RANKS. A row is one paper's report, which is what a paper count counts.
    reports: pl.DataFrame


def _download(path: Path) -> None:
    """Download into a partial file, so that an interrupted download is not read later."""
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".partial")
    url = f"https://zenodo.org/records/{ZENODO_RECORD}/files/{FILE}"
    with urllib.request.urlopen(url) as response, open(partial, "wb") as out:
        shutil.copyfileobj(response, out)
        # A dropped connection ends the copy without an error.
        if response.length:
            raise OSError(f"the download of {url} stopped early")
    partial.replace(path)


def read(cache_dir: Path) -> Lotus:
    """Read LOTUS from the cache, and download it first if the cache does not hold it."""
    path = cache_dir / f"lotus-{ZENODO_RECORD}-{FILE}"
    if not path.exists():
        print(f"Downloading LOTUS to {path}")
        _download(path)

    columns = [
        "structure_inchikey",
        "organism_name",
        *_MOLECULE_COLUMNS,
        *_TAXON_COLUMNS,
    ]
    table = pl.read_csv(
        path, columns=columns, null_values=_NA_VALUES, infer_schema=False
    ).rename({**_TAXON_COLUMNS, **_MOLECULE_COLUMNS})

    species = (
        table.filter(pl.col("species").is_not_null())
        .group_by([*RANKS, "species"])
        .agg(names=pl.col("organism_name").drop_nulls().unique().sort())
        .sort([*RANKS, "species"], nulls_last=True)
    )
    reports = table.select(
        "species",
        "pathway",
        "superclass",
        "npc_class",
        molecule=pl.col("structure_inchikey").str.slice(0, 14),
    )
    return Lotus(species=species, reports=reports)
