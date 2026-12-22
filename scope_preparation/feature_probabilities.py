"""The commands of feature-probabilities that a preparation calls.

feature-probabilities keeps its own uv environment, so its commands run as processes there.
"""

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

from scope_preparation.settings import Sources

# The exit status of `annotate --files-from-metadata` when its batch went through and single
# files failed or were missing.
FILES_LEFT_OUT = 3


class FeatureProbabilitiesError(Exception):
    """A metadata table or a feature-probabilities command that cannot be used."""


def _command(sources: Sources, name: str, table: Path, *options: str) -> list[str]:
    """The command `name` of feature-probabilities on the files that `table` names."""
    return [
        *("uv", "run", "--frozen", name),
        *("--mzml-dir", str(Path(sources.metadata).parent)),
        *("--metadata-csv", str(table)),
        *("--db", sources.database),
        *options,
    ]


def annotate_command(sources: Sources, table: Path) -> list[str]:
    return _command(sources, "annotate", table, "--files-from-metadata")


def _repository(sources: Sources) -> Path:
    repository = Path(sources.feature_probabilities)
    if not repository.is_dir():
        raise FeatureProbabilitiesError(
            f"there is no feature-probabilities directory {repository}; "
            "name it with --feature-probabilities"
        )
    return repository


def _output_of(sources: Sources, command: list[str]) -> str:
    """Run a command of feature-probabilities and give what it writes to stdout."""
    repository = _repository(sources)
    done = subprocess.run(command, cwd=repository, capture_output=True, text=True)
    if done.returncode:
        raise FeatureProbabilitiesError(
            f"{' '.join(command[3:])} failed in {repository}:\n{done.stderr.strip()}"
        )
    return done.stdout


def annotate_plan(sources: Sources, table: Path) -> tuple[list[str], list[str]]:
    """The files that `table` names that need annotating, and those missing from disk, as
    `annotate --plan` lists them. It starts no SIRIUS.
    """
    command = [*annotate_command(sources, table.resolve()), "--plan"]
    [_, *rows] = csv.reader(_output_of(sources, command).splitlines(), delimiter="\t")
    needed = [name for name, status in rows if status == "needs_sirius"]
    missing = [name for name, status in rows if status == "missing"]
    return needed, missing


def annotate(sources: Sources, table: Path) -> None:
    """Annotate the files that `table` names. This starts SIRIUS and can take hours.

    The command writes to the terminal of this process. It returns here also when single
    files failed or were missing, and raises when the batch did not go through.
    """
    repository = _repository(sources)
    sys.stdout.flush()
    status = subprocess.run(
        annotate_command(sources, table.resolve()),
        cwd=repository,
        # A log file of a run of hours shows its progress.
        env={**os.environ, "PYTHONUNBUFFERED": "1"},
    ).returncode
    if status not in (0, FILES_LEFT_OUT):
        raise FeatureProbabilitiesError(
            f"annotate stopped with status {status} before the end of its "
            "batch; see its output above. This is not a failure of single files, so "
            "--allow-missing does not pass over it. The runs that it finished are kept. "
            "Fix the cause and prepare this inference again by its name."
        )


def export_scores(sources: Sources, table: Path, output: Path) -> dict:
    """Write the scores of the files that `table` names to `output`, and give the report
    of `export-scores`. A file without a SIRIUS run makes it fail.
    """
    command = _command(
        sources, "export-scores", table.resolve(), "--output", str(output.resolve())
    )
    return json.loads(_output_of(sources, command))
