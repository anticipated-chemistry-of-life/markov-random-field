"""Drive `prepare` with mass-spec data and read back the mass-spec file."""

import json

import pytest

HEADER = "species\textract\trun\tfilter\tfeature\tmolecule\tlog_correct_density\tlog_incorrect_density"


def _row(
    feature="F1",
    molecule="AAAAAAAAAAAAAA",
    mode="pos",
    instrument="Q Exactive",
    method="ethyl_acetate",
    correct="-1.5",
    incorrect="-2.5",
):
    return (feature, molecule, mode, instrument, method, correct, incorrect)


def _one_run(workspace, rows, taxon="Rosa canina"):
    workspace.annotated({"a.mzML": (taxon, "R1")})
    workspace.run("R1", rows)


def _prepare(workspace, *arguments, name="roses"):
    return workspace.prepare(name, "--taxon", "Rosaceae", *arguments)


def _ms_data(workspace, *arguments, name="roses") -> list[list[str]]:
    result = _prepare(workspace, *arguments, name=name)
    assert result.exit_code == 0, result.output
    lines = (workspace.inferences / name / "ms_data.tsv").read_text().splitlines()
    assert lines[0] == HEADER
    return [line.split("\t") for line in lines[1:]]


def _settings(workspace) -> dict:
    return json.loads((workspace.inferences / "roses" / "settings.json").read_text())


def _assert_incomplete(workspace):
    out = workspace.inferences / "roses"
    left = {path.name for path in out.iterdir()} if out.exists() else set()
    assert not {"settings.json", "ms_data.tsv", "ms_data.tsv.partial"} & left
    assert not any(name.startswith(".export") for name in left)


def test_default_label_is_the_ionization_mode(workspace):
    _one_run(workspace, [_row(), _row("F2", "BBBBBBBBBBBBBB", "neg", correct="-0.5", incorrect="-3.0")])

    assert _ms_data(workspace) == [
        ["Rosa_canina", "E1", "R1", "pos", "F1", "AAAAAAAAAAAAAA", "-1.5", "-2.5"],
        ["Rosa_canina", "E1", "R1", "neg", "F2", "BBBBBBBBBBBBBB", "-0.5", "-3.0"],
    ]


def test_label_joins_the_chosen_conditions_and_dashes_spaces_and_underscores(workspace):
    _one_run(workspace, [_row()])

    [row] = _ms_data(
        workspace, "--filter-by", "ionization_mode,instrument_type,extraction_method"
    )

    assert row[3] == "pos-Q-Exactive-ethyl-acetate"


def test_a_row_without_a_chosen_condition_stops_preparation(workspace):
    workspace.annotated({f"{run}.mzML": ("Rosa canina", run) for run in ("R1", "R2", "R3")})
    workspace.run("R1", [_row(instrument="")])
    workspace.run("R2", [_row(instrument="Orbitrap")])
    workspace.run("R3", [_row(instrument=" ")])

    result = _prepare(workspace, "--filter-by", "ionization_mode,instrument_type")

    assert result.exit_code != 0
    assert "2 of 3 rows" in result.output
    assert "R1" in result.output and "R3" in result.output
    assert "R2" not in result.output
    _assert_incomplete(workspace)


def test_max_log_ratio_caps_only_rows_above_it(workspace):
    workspace.annotated(
        {"a.mzML": ("Rosa canina", "R1"), "b.mzML": ("Prunus avium", "R2")}
    )
    # log ratio 252.5: capped to 10 by raising the incorrect density.
    workspace.run("R1", [_row(correct="-53.0", incorrect="-305.5")])
    # log ratio exactly 10, and a negative one: written as exported.
    workspace.run(
        "R2",
        [
            _row(correct="-2.50", incorrect="-12.50"),
            _row("F2", correct="-400.0", incorrect="-12.0"),
        ],
    )

    result = _prepare(workspace, "--max-log-ratio", "10")

    assert result.exit_code == 0, result.output
    assert "capped 1 of 3 rows" in result.output
    lines = (workspace.inferences / "roses" / "ms_data.tsv").read_text().splitlines()
    assert sorted(line.split("\t")[6:] for line in lines[1:]) == [
        ["-2.50", "-12.50"],
        ["-400.0", "-12.0"],
        ["-53.0", "-63.0"],
    ]


def test_max_log_ratio_must_be_positive(workspace):
    _one_run(workspace, [_row()])

    result = _prepare(workspace, "--max-log-ratio", "0")

    assert result.exit_code != 0
    assert not (workspace.inferences / "roses").exists()


def test_an_unknown_filter_condition_is_refused(workspace):
    _one_run(workspace, [_row()])

    result = _prepare(workspace, "--filter-by", "ionization_mode,colour")

    assert result.exit_code != 0
    assert "colour" in result.output
    assert not (workspace.inferences / "roses").exists()


def test_the_species_is_the_one_that_selected_the_file(workspace):
    workspace.annotated(
        {
            "a.mzML": ("Prunus padus subsp. padus", "R1"),
            "b.mzML": ("Prunus  padus", "R2"),
            "c.mzML": ("Rosa lutetiana", "R3"),
            "d.mzML": ("Bellis perennis", "R4"),
        }
    )
    # What the database calls the species of a run plays no part.
    for run in ("R1", "R2", "R3", "R4"):
        workspace.run(run, [_row(molecule="outside the tree")], species="Bellis perennis")

    rows = _ms_data(workspace)

    # The daisy is outside the scope. The structure outside the molecule tree is kept.
    assert [(row[0], row[2], row[5]) for row in rows] == [
        ("Prunus_padus", "R1", "outside_the_tree"),
        ("Prunus_padus", "R2", "outside_the_tree"),
        ("Rosa_canina", "R3", "outside_the_tree"),
    ]


def test_shared_bytes_and_shared_extracts_are_neither_lost_nor_counted_twice(workspace):
    workspace.annotated(
        {
            # Two files with equal bytes, under two names of one species: one run.
            "a.mzML": ("Rosa canina", "R1"),
            "copy.mzML": ("Rosa lutetiana", "R1"),
            # Two runs of one extract, and one of another species with that extract.
            "b.mzML": ("Rosa canina", "R2"),
            "c.mzML": ("Prunus avium", "R3"),
        }
    )
    for run in ("R1", "R2", "R3"):
        workspace.run(run, [_row()], extract="E7")

    rows = _ms_data(workspace)

    assert [(row[0], row[1], row[2]) for row in rows] == [
        ("Prunus_avium", "E7", "R3"),
        ("Rosa_canina", "E7", "R1"),
        ("Rosa_canina", "E7", "R2"),
    ]


def test_equal_bytes_under_two_species_stop_preparation(workspace):
    workspace.annotated(
        {"a.mzML": ("Rosa canina", "R1"), "b.mzML": ("Prunus avium", "R1")}
    )
    workspace.run("R1", [_row()])

    result = _prepare(workspace)

    assert result.exit_code != 0
    assert "a.mzML" in result.output and "b.mzML" in result.output
    _assert_incomplete(workspace)


def test_annotated_files_are_not_annotated_again(workspace):
    _one_run(workspace, [_row()])

    _ms_data(workspace)

    assert workspace.calls() == ["export-scores"]
    settings = _settings(workspace)
    assert settings["options"] == {
        "lotus_only": False,
        "filter_by": ["ionization_mode"],
        "max_log_ratio": None,
    }
    assert settings["mass_spec"]["metadata"] == str(workspace.metadata)
    assert settings["calibration_model"] == {
        "id": 2,
        "artifact_path": "models/newest.pkl",
    }
    out = workspace.inferences / "roses"
    assert {path.name for path in out.iterdir()} >= {"species.tsv", "lotus.tsv"}
    assert not any(path.name.startswith(".export") for path in out.iterdir())


def test_new_files_are_annotated_and_the_output_of_annotate_is_shown(workspace, capfd):
    _one_run(workspace, [_row()])
    workspace.database.write_text("")

    _ms_data(workspace)

    assert workspace.calls() == ["annotate", "export-scores"]
    # Written by the process itself to the terminal, not collected by preparation.
    assert "SIRIUS analyses a.mzML" in capfd.readouterr().out


@pytest.mark.parametrize("failing", ["annotate", "export"])
def test_a_failure_leaves_the_inference_incomplete_and_resumable(workspace, failing):
    workspace.annotated(
        {"a.mzML": ("Prunus avium", "R1"), "b.mzML": ("Rosa canina", "R2")}
    )
    workspace.run("R1", [_row()])
    workspace.run("R2", [_row()])
    if failing == "annotate":
        workspace.database.write_text("")
        broken = workspace.features / "annotate_fails"
        broken.touch()
    else:
        broken = workspace.features / "export_fails"
        broken.write_text("b.mzML")

    result = _prepare(workspace)

    assert result.exit_code != 0
    _assert_incomplete(workspace)

    broken.unlink()
    resumed = workspace.prepare("roses")
    assert resumed.exit_code == 0, resumed.output
    assert _settings(workspace)["calibration_model"]["id"] == 2


def test_a_missing_file_stops_preparation_before_annotating(workspace):
    workspace.files(
        {"a.mzML": "Rosa canina", "gone.mzML": "Rosa canina"}, missing=("gone.mzML",)
    )

    result = _prepare(workspace)

    assert result.exit_code != 0
    assert "gone.mzML" in result.output
    assert workspace.calls() == []
    _assert_incomplete(workspace)


def test_a_structure_without_densities_stops_and_says_how_to_apply_the_model(workspace):
    _one_run(workspace, [_row(), _row("F2", correct="", incorrect="")])

    result = _prepare(workspace)

    assert result.exit_code != 0
    assert "1 of 2 rows" in result.output
    assert "uv run --frozen annotate" in result.output
    assert "models/newest.pkl" in result.output
    assert workspace.calls() == ["export-scores"]
    _assert_incomplete(workspace)


def test_identical_inputs_give_identical_mass_spec_files(workspace):
    workspace.annotated(
        {"a.mzML": ("Prunus avium", "R1"), "b.mzML": ("Rosa canina", "R2")}
    )
    workspace.run("R1", [_row()])
    workspace.run("R2", [_row()])

    _ms_data(workspace, name="first")
    _ms_data(workspace, name="second")

    first, second = (workspace.inferences / name for name in ("first", "second"))
    assert (first / "ms_data.tsv").read_bytes() == (second / "ms_data.tsv").read_bytes()
    assert (first / "settings.json").read_bytes() == (second / "settings.json").read_bytes()


def test_the_name_alone_takes_the_recorded_options(workspace):
    _one_run(workspace, [_row()])
    assert _prepare(workspace, "--filter-by", "instrument_type", "--plan").exit_code == 0

    other = workspace.prepare("roses", "--filter-by", "ionization_mode")
    result = workspace.prepare("roses")

    assert other.exit_code != 0
    assert "another request" in other.output
    assert result.exit_code == 0, result.output
    row = (workspace.inferences / "roses" / "ms_data.tsv").read_text().splitlines()[1]
    assert row.split("\t")[3] == "Q-Exactive"
