"""Where scope preparation reads and writes: directories, file names and the settings file.

An inference directory holds two JSON files. The request file is written first and says what
was asked for, so the name alone can finish an interrupted preparation. The settings file is
written last: it repeats the request, adds the derived values, and marks the preparation as
complete.

Each launch of an inference has its own directory below it, with a record of its options and
the output of `acol`.
"""

import json
import os
from dataclasses import dataclass
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parents[1]

SPECIES_TREE = "species.tsv"
MOLECULE_TREE = "molecules.tsv"
LOTUS_RECORDS = "lotus.tsv"
SPECIES_PAPER_COUNTS = "species_paper_counts.tsv"
MOLECULE_PAPER_COUNTS = "molecules_paper_counts.tsv"
DROPPED_FILES = "dropped_files.tsv"
# The files of the scope that had no SIRIUS run when they were last counted.
FILES_TO_ANNOTATE = "files_to_annotate.txt"
MS_DATA = "ms_data.tsv"
# The files that the last whole batch of `annotate` left without a SIRIUS run.
FAILED_FILES = "failed_files.json"
REQUEST = "request.json"
SETTINGS = "settings.json"
LAUNCHES = "launches"
LAUNCH_RECORD = "launch.json"
# `acol` starts the name of every output file with this.
OUTPUT_PREFIX = "acol"
Y_POSTERIOR = f"{OUTPUT_PREFIX}_Y_posterior.tsv"
ANNOTATED_Y_POSTERIOR = f"{OUTPUT_PREFIX}_Y_posterior_annotated.tsv"

# The prior on the LOTUS false-record rate epsilon is Beta(4, 4 / mean). A manual check of
# LOTUS found 97 of 100 records true (Rutz et al. 2022, eLife 11:e70780). The mean spreads
# that share of false records over every cell of the field.
EPSILON_PRIOR_ALPHA = 4
FALSE_RECORD_SHARE = 0.03


def inferences_dir() -> Path:
    """The directory that holds one directory per inference. `ACOL_INFERENCES_DIR` moves it."""
    return Path(
        os.environ.get("ACOL_INFERENCES_DIR") or REPOSITORY / "inferences"
    ).absolute()


def ntfy_topic() -> str | None:
    """The topic of the notifications. `ACOL_NTFY_TOPIC` sets it, and None sends none.

    Anyone who knows the topic can read the messages.
    """
    return os.environ.get("ACOL_NTFY_TOPIC") or None


def ntfy_server() -> str:
    """The ntfy server. `ACOL_NTFY_SERVER` replaces the public one."""
    return os.environ.get("ACOL_NTFY_SERVER") or "https://ntfy.sh"


def inference_dir(inference: str) -> Path:
    return inferences_dir() / inference


def launches_dir(inference: str) -> Path:
    return inference_dir(inference) / LAUNCHES


def launch_dir(inference: str, launch: str) -> Path:
    return launches_dir(inference) / launch


def cache_dir() -> Path:
    """The directory that holds downloads. `ACOL_CACHE_DIR` moves it."""
    return Path(os.environ.get("ACOL_CACHE_DIR") or REPOSITORY / ".cache")


@dataclass(frozen=True)
class Sources:
    """Where the mass-spec data comes from."""

    feature_probabilities: str
    metadata: str
    database: str

    @classmethod
    def resolve(
        cls,
        feature_probabilities: str | None,
        metadata: str | None,
        database: str | None,
    ) -> "Sources":
        """The paths given, and the default for the rest. The default location is the
        sibling directory of this repository, and the two others lie in the location.
        """
        location = Path(
            feature_probabilities or REPOSITORY.parent / "feature-probabilities"
        ).resolve()
        return cls(
            str(location),
            str(Path(metadata or location / "mzml" / "dbgi_massive_metadata_20260806.tsv").resolve()),
            str(Path(database or location / "db" / "database.duckdb").resolve()),
        )


def epsilon_prior(records: int, species_leaves: int, molecule_leaves: int) -> dict:
    """The prior on epsilon for a scope. The chain starts at the prior mean."""
    mean = FALSE_RECORD_SHARE * records / (species_leaves * molecule_leaves)
    return {
        "prior_alpha": EPSILON_PRIOR_ALPHA,
        "prior_beta": EPSILON_PRIOR_ALPHA / mean,
        "start": mean,
    }


def read_json(path: Path) -> dict:
    return json.loads(path.read_text())


def write_json(path: Path, content: dict) -> None:
    """Write `path` in one step, so that it is never half written."""
    partial = path.with_name(path.name + ".partial")
    partial.write_text(json.dumps(content, indent=2) + "\n")
    partial.replace(path)
