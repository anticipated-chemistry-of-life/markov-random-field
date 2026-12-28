"""Drive `prepare` with mass-spec data and read back the mass-spec file."""

import json

import pytest

HEADER = "species\textract\trun\tfilter\tfeature\tmolecule\tlog_evidence_ratio"


def _row(
    feature="F1",
    molecule="AAAAAAAAAAAAAA",
    mode="pos",
    instrument="Q Exactive",
    method="ethyl_acetate",
    ratio="1.5",
):
    return (feature, molecule, mode, instrument, method, ratio)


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
    # The value reaches the file as the export wrote it, digit for digit.
    _one_run(workspace, [_row(), _row("F2", "BBBBBBBBBBBBBB", "neg", ratio="-3.10000000000000009")])

    assert _ms_data(workspace) == [
        ["Rosa_canina", "E1", "R1", "pos", "F1", "AAAAAAAAAAAAAA", "1.5"],
        ["Rosa_canina", "E1", "R1", "neg", "F2", "BBBBBBBBBBBBBB", "-3.10000000000000009"],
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
    workspace.run("R1", [_row(ratio="252.5")])
    # Exactly the cap, and a negative value: written as exported.
    workspace.run("R2", [_row(ratio="10.00"), _row("F2", ratio="-388.0")])

    result = _prepare(workspace, "--max-log-ratio", "10")

    assert result.exit_code == 0, result.output
    assert "capped 1 of 3 rows" in result.output
    lines = (workspace.inferences / "roses" / "ms_data.tsv").read_text().splitlines()
    assert [line.split("\t")[6:] for line in lines[1:]] == [["10.00"], ["-388.0"], ["10.0"]]


@pytest.mark.parametrize("value", ["nan", "inf"])
def test_max_log_ratio_does_not_hide_a_value_that_is_not_finite(workspace, value):
    # `acol` refuses such a value, so the cap must not turn it into a finite one.
    _one_run(workspace, [_row(ratio=value)])

    [row] = _ms_data(workspace, "--max-log-ratio", "10")

    assert row[6] == value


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
    for run in ("R1", "R2", "R3", "R4"):
        workspace.run(run, [_row(molecule="outside the tree")])

    rows = _ms_data(workspace)

    # The daisy is outside the scope. The structure outside the molecule tree is kept.
    assert [(row[0], row[2], row[5]) for row in rows] == [
        # The rows of one species keep the order of the export, which is by stored name.
        ("Prunus_padus", "R2", "outside_the_tree"),
        ("Prunus_padus", "R1", "outside_the_tree"),
        ("Rosa_canina", "R3", "outside_the_tree"),
    ]
    assert workspace.calls() == ["export-scores"]


def test_rows_are_ordered_by_the_matched_species_not_the_stored_name(workspace):
    workspace.annotated(
        {
            "a.mzML": ("Rosa damascena", "R1"),
            # Stored after "Rosa damascena", matched to the species before it.
            "b.mzML": ("Rosa lutetiana", "R2"),
            "c.mzML": ("Rosa canina", "R3"),
        }
    )
    for run, extract in (("R1", "E1"), ("R2", "E2"), ("R3", "E3")):
        workspace.run(run, [_row("F2"), _row("F1")], extract=extract)

    rows = _ms_data(workspace)

    assert [(row[0], row[2], row[4]) for row in rows] == [
        ("Rosa_canina", "R3", "F2"),
        ("Rosa_canina", "R3", "F1"),
        ("Rosa_canina", "R2", "F2"),
        ("Rosa_canina", "R2", "F1"),
        ("Rosa_damascena", "R1", "F2"),
        ("Rosa_damascena", "R1", "F1"),
    ]


def test_shared_bytes_and_shared_extracts_are_neither_lost_nor_counted_twice(workspace):
    workspace.annotated(
        {
            # Two files with equal bytes: one run.
            "a.mzML": ("Rosa canina", "R1"),
            "copy.mzML": ("Rosa canina", "R1"),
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
    assert settings["calibration_model_id"] == 2
    out = workspace.inferences / "roses"
    assert {path.name for path in out.iterdir()} >= {"species.tsv", "lotus.tsv"}
    assert not any(path.name.startswith(".export") for path in out.iterdir())


def test_new_files_are_annotated_and_the_output_of_annotate_is_shown(workspace, capfd):
    _one_run(workspace, [_row()])
    workspace.database.write_text("")

    result = _prepare(workspace)

    assert result.exit_code == 0, result.output
    assert workspace.calls() == ["annotate", "export-scores"]
    # `annotate` writes to the terminal itself.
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
        broken = workspace.features / "failing"
        broken.write_text("b.mzML")
    else:
        broken = workspace.features / "export_fails"
        broken.write_text("b.mzML")

    result = _prepare(workspace)

    assert result.exit_code != 0
    _assert_incomplete(workspace)

    broken.unlink()
    resumed = workspace.prepare("roses")
    assert resumed.exit_code == 0, resumed.output
    assert _settings(workspace)["calibration_model_id"] == 2


def test_a_missing_file_stops_preparation_before_annotating(workspace):
    workspace.files(
        {"a.mzML": "Rosa canina", "gone.mzML": "Rosa canina"}, missing=("gone.mzML",)
    )

    result = _prepare(workspace)

    assert result.exit_code != 0
    assert "gone.mzML" in result.output
    assert workspace.calls() == []
    _assert_incomplete(workspace)


def test_a_structure_without_a_value_stops_and_says_how_to_apply_the_model(workspace):
    _one_run(workspace, [_row(), _row("F2", ratio="")])

    result = _prepare(workspace)

    assert result.exit_code != 0
    assert "1 of 2 rows" in result.output
    assert "uv run --frozen annotate" in result.output
    assert "calibration model 2" in result.output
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


def _filters(workspace) -> list[str]:
    lines = (workspace.inferences / "roses" / "ms_data.tsv").read_text().splitlines()
    return [line.split("\t")[3] for line in lines[1:]]


def test_the_name_alone_takes_the_recorded_options_and_those_given(workspace):
    _one_run(workspace, [_row()])
    assert _prepare(workspace, "--filter-by", "instrument_type", "--plan").exit_code == 0

    result = workspace.prepare("roses", "--max-log-ratio", "0.5")

    assert result.exit_code == 0, result.output
    assert _filters(workspace) == ["Q-Exactive"]
    assert _settings(workspace)["options"] == {
        "lotus_only": False,
        "filter_by": ["instrument_type"],
        "max_log_ratio": 0.5,
    }


def test_a_scope_given_again_is_a_full_request_that_replaces_the_record(workspace):
    _one_run(workspace, [_row()])
    assert _prepare(workspace, "--filter-by", "instrument_type", "--plan").exit_code == 0

    result = _prepare(workspace, "--max-log-ratio", "0.5")

    assert result.exit_code == 0, result.output
    assert _filters(workspace) == ["pos"]
    assert _settings(workspace)["options"]["max_log_ratio"] == 0.5


@pytest.mark.parametrize("rerun", [("roses",), ("roses", "--taxon", "Rosaceae")])
def test_lotus_only_after_a_plan_removes_the_mass_spec_files(workspace, rerun):
    _one_run(workspace, [_row()])
    assert _prepare(workspace, "--plan").exit_code == 0

    result = workspace.prepare(*rerun, "--lotus-only")

    assert result.exit_code == 0, result.output
    names = {path.name for path in (workspace.inferences / "roses").iterdir()}
    assert names == {
        "request.json",
        "settings.json",
        "species.tsv",
        "molecules.tsv",
        "lotus.tsv",
        "species_paper_counts.tsv",
        "molecules_paper_counts.tsv",
    }


@pytest.mark.parametrize("finished", [False, True])
def test_another_scope_is_refused(workspace, finished):
    _one_run(workspace, [_row()])
    assert _prepare(workspace, *([] if finished else ["--plan"])).exit_code == 0

    result = workspace.prepare("roses", "--taxon", "Rosa")

    assert result.exit_code != 0
    assert "another request" in result.output


@pytest.mark.parametrize(
    "change",
    [
        ("--max-log-ratio", "3"),
        ("--filter-by", "instrument_type"),
        ("--lotus-only",),
        ("--taxon", "Rosaceae", "--max-log-ratio", "3"),
    ],
)
def test_a_finished_inference_refuses_every_change(workspace, change):
    _one_run(workspace, [_row()])
    assert _prepare(workspace).exit_code == 0

    result = workspace.prepare("roses", *change)

    assert result.exit_code != 0
    assert "another request" in result.output
