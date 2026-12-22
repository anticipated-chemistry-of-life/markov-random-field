"""Drive `prepare` where files fail in SIRIUS or are missing, and where it is interrupted."""

import json
import os
import shutil
import signal
import subprocess
import sys

import pytest

from scope_preparation import settings

FILES = {"a.mzML": ("Rosa canina", "R1"), "b.mzML": ("Prunus avium", "R2")}
FAILED = "SIRIUS annotation failed"
MISSING = "mzML missing from disk"


def _unannotated(workspace, files=FILES, failing=()):
    """`files`, none of them annotated yet, of which SIRIUS fails on `failing`."""
    workspace.annotated(files)
    workspace.database.write_text("")
    for _, run in files.values():
        workspace.run(run, [("F1", "AAAAAAAAAAAAAA", "pos", "Orbitrap", "ea", "-1.5", "-2.5")])
    (workspace.features / "failing").write_text("\n".join(failing))


def _start(workspace, *arguments):
    return workspace.prepare("roses", "--taxon", "Rosaceae", *arguments)


def _out(workspace):
    return workspace.inferences / "roses"


def _settings(workspace) -> dict:
    return json.loads((_out(workspace) / "settings.json").read_text())


def _runs(workspace) -> list[str]:
    lines = (_out(workspace) / "ms_data.tsv").read_text().splitlines()[1:]
    return sorted(line.split("\t")[2] for line in lines)


def _assert_incomplete(workspace):
    assert not (_out(workspace) / "settings.json").exists()
    assert not (_out(workspace) / "ms_data.tsv").exists()


def test_failed_files_are_listed_by_name_and_a_rerun_retries_only_them(workspace):
    _unannotated(workspace, failing=["b.mzML"])

    result = _start(workspace)

    assert result.exit_code != 0
    assert f"b.mzML ({FAILED})" in result.output
    assert "--allow-missing" in result.output
    _assert_incomplete(workspace)

    (workspace.features / "failing").unlink()
    resumed = workspace.prepare("roses")

    assert resumed.exit_code == 0, resumed.output
    assert workspace.sirius_files() == ["a.mzML", "b.mzML", "b.mzML"]
    assert _runs(workspace) == ["R1", "R2"]
    assert _settings(workspace)["left_out"] == []


@pytest.mark.parametrize("rerun", [("roses",), ("roses", "--taxon", "Rosaceae")])
def test_allow_missing_after_a_failure_starts_no_sirius_and_records_the_file(
    workspace, rerun
):
    _unannotated(workspace, failing=["b.mzML"])
    assert _start(workspace).exit_code != 0

    result = workspace.prepare(*rerun, "--allow-missing")

    assert result.exit_code == 0, result.output
    assert workspace.sirius_files() == ["a.mzML", "b.mzML"]
    assert workspace.calls() == ["annotate", "export-scores"]
    assert _runs(workspace) == ["R1"]
    assert _settings(workspace)["allow_missing"] is True
    assert _settings(workspace)["left_out"] == [{"filename": "b.mzML", "reason": FAILED}]
    assert workspace.dropped() == {"b.mzML": FAILED}


def test_allow_missing_from_the_start_leaves_out_failed_and_missing_files(workspace):
    files = FILES | {"gone.mzML": ("Rosa damascena", "R3")}
    _unannotated(workspace, files, failing=["b.mzML"])
    (workspace.metadata.parent / "gone.mzML").unlink()

    result = _start(workspace, "--allow-missing")

    assert result.exit_code == 0, result.output
    assert _runs(workspace) == ["R1"]
    assert _settings(workspace)["left_out"] == [
        {"filename": "b.mzML", "reason": FAILED},
        {"filename": "gone.mzML", "reason": MISSING},
    ]


def test_allow_missing_annotates_the_files_that_were_never_tried(workspace):
    _unannotated(workspace, failing=["a.mzML"])
    (workspace.features / "annotate_refuses").write_text("no SIRIUS credentials")
    assert _start(workspace).exit_code != 0
    (workspace.features / "annotate_refuses").unlink()

    result = workspace.prepare("roses", "--allow-missing")

    assert result.exit_code == 0, result.output
    assert workspace.sirius_files() == ["a.mzML", "b.mzML"]
    assert _runs(workspace) == ["R2"]


def test_a_missing_file_is_left_out_only_with_permission(workspace):
    workspace.annotated(FILES)
    for run in ("R1", "R2"):
        workspace.run(run, [("F1", "A", "pos", "Orbitrap", "ea", "-1.5", "-2.5")])
    (workspace.metadata.parent / "b.mzML").unlink()

    result = _start(workspace)
    assert result.exit_code != 0
    assert f"b.mzML ({MISSING})" in result.output
    _assert_incomplete(workspace)

    resumed = workspace.prepare("roses", "--allow-missing")
    assert resumed.exit_code == 0, resumed.output
    assert workspace.calls() == ["export-scores"]
    assert _settings(workspace)["left_out"] == [{"filename": "b.mzML", "reason": MISSING}]


@pytest.mark.parametrize("flag", ["annotate_refuses", "annotate_killed"])
def test_allow_missing_does_not_pass_over_a_batch_that_stopped(workspace, flag):
    _unannotated(workspace)
    (workspace.features / flag).write_text("wrong SIRIUS version")

    result = _start(workspace, "--allow-missing")

    assert result.exit_code != 0
    assert "before the end of its batch" in result.output
    _assert_incomplete(workspace)


def test_leaving_out_every_file_stops_and_suggests_lotus_only(workspace):
    _unannotated(workspace, failing=list(FILES))

    result = _start(workspace, "--allow-missing")

    assert result.exit_code != 0
    assert "--lotus-only" in result.output
    _assert_incomplete(workspace)


def test_a_rerun_takes_a_database_annotated_elsewhere(workspace, tmp_path):
    _unannotated(workspace, failing=list(FILES))
    assert _start(workspace).exit_code != 0
    cluster = tmp_path / "cluster.duckdb"
    cluster.write_text("a.mzML\nb.mzML")

    result = workspace.prepare("roses", "--db", str(cluster))

    assert result.exit_code == 0, result.output
    assert workspace.sirius_files() == ["a.mzML", "b.mzML"]
    assert _settings(workspace)["mass_spec"]["database"] == str(cluster)
    # The settings now say what a complete inference was made from, and stay so.
    for change in (["--db", str(workspace.database)], ["--allow-missing"]):
        refused = workspace.prepare("roses", *change)
        assert refused.exit_code != 0, refused.output
    assert workspace.prepare("roses").exit_code == 0


def test_a_rerun_takes_another_feature_probabilities_directory(workspace, tmp_path):
    workspace.annotated(FILES)
    for run in ("R1", "R2"):
        workspace.run(run, [("F1", "A", "pos", "Orbitrap", "ea", "-1.5", "-2.5")])
    assert _start(workspace, "--plan").exit_code == 0
    moved = tmp_path / "moved"
    shutil.copytree(workspace.features, moved)
    (moved / "calls.txt").unlink()

    result = workspace.prepare("roses", "--feature-probabilities", str(moved))

    assert result.exit_code == 0, result.output
    assert (moved / "calls.txt").exists()
    assert _settings(workspace)["mass_spec"]["feature_probabilities"] == str(moved)


def test_a_rerun_by_name_takes_another_metadata_table(workspace, tmp_path):
    workspace.annotated(FILES)
    assert _start(workspace, "--plan").exit_code == 0

    other = tmp_path / "other"
    shutil.copytree(workspace.metadata.parent, other)
    table = (other / workspace.metadata.name).rename(other / "table.csv")
    table.write_text(table.read_text().replace("\t", ","))

    result = workspace.prepare("roses", "--metadata", str(table), "--plan")

    assert result.exit_code == 0, result.output
    # The table of the earlier request is gone.
    assert (_out(workspace) / "metadata.csv").exists()
    assert not (_out(workspace) / "metadata.tsv").exists()


def test_the_files_that_are_not_tried_again_are_named(workspace):
    _unannotated(workspace, failing=["b.mzML"])
    assert _start(workspace).exit_code != 0

    result = workspace.prepare("roses", "--allow-missing")

    assert result.exit_code == 0, result.output
    assert "not tried again" in result.output
    assert "\n  b.mzML" in result.output
    assert str(_out(workspace) / "failed_files.json") in result.output


@pytest.mark.parametrize("moved", ["--db", "--feature-probabilities"])
def test_a_failure_recorded_for_other_sources_is_tried_again(workspace, tmp_path, moved):
    _unannotated(workspace, failing=["b.mzML"])
    assert _start(workspace).exit_code != 0
    (workspace.features / "failing").unlink()
    if moved == "--db":
        other = tmp_path / "other.duckdb"
        other.write_text("a.mzML")
        ran = workspace.features
    else:
        other = ran = tmp_path / "moved"
        shutil.copytree(workspace.features, other)

    result = workspace.prepare("roses", moved, str(other), "--allow-missing")

    assert result.exit_code == 0, result.output
    assert (ran / "sirius.txt").read_text().split()[-1] == "b.mzML"
    assert _settings(workspace)["left_out"] == []


@pytest.mark.parametrize("step", ["plan", "annotate", "export"])
def test_a_killed_preparation_is_incomplete_and_resumes(workspace, step):
    _unannotated(workspace)
    (workspace.features / "kill_at").write_text(step)

    killed = subprocess.run(
        [sys.executable, "-m", "scope_preparation.cli", "prepare", "roses", "--taxon",
         "Rosaceae", "--feature-probabilities", str(workspace.features)],
        cwd=settings.REPOSITORY,
        env={**os.environ, **workspace.env},
        capture_output=True,
    )

    assert killed.returncode == -signal.SIGKILL, killed.stderr
    assert not (_out(workspace) / "settings.json").exists()

    resumed = workspace.prepare("roses")

    assert resumed.exit_code == 0, resumed.output
    assert workspace.sirius_files() == ["a.mzML", "b.mzML"]
    assert _runs(workspace) == ["R1", "R2"]
    assert not any(p.name.startswith(".export") or p.suffix == ".partial" for p in _out(workspace).iterdir())
