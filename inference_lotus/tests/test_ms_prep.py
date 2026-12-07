"""Drive ms_prep's command line on a tiny export and read back the file it writes."""

from pathlib import Path

from click.testing import CliRunner

from ms_prep import main

EXPORT_HEADER = (
    "species,extract_id,run_id,feature_id,inchikey_2d,ionization_mode,instrument_type,"
    "extraction_method,log_correct_density,log_incorrect_density"
)


def _run_ms_prep(tmp_path: Path, rows: list[str], *options: str):
    scores = tmp_path / "scores.csv"
    scores.write_text("\n".join([EXPORT_HEADER, *rows]) + "\n")
    out = tmp_path / "ms_data.tsv"
    result = CliRunner().invoke(
        main, ["--scores", str(scores), "--out", str(out), *options]
    )
    return result, out


def test_default_label_is_the_ionization_mode(tmp_path):
    result, out = _run_ms_prep(
        tmp_path,
        [
            "Homo sapiens,E1,R1,F1,AAAA,pos,Q Exactive,ethyl_acetate,-1.5,-2.5",
            "Homo sapiens,E1,R2,F2,BBBB,neg,Q Exactive,ethyl_acetate,-0.5,-3.0",
        ],
    )

    assert result.exit_code == 0, result.output
    assert out.read_text().splitlines() == [
        "species\textract\trun\tfilter\tfeature\tmolecule\tlog_correct_density\tlog_incorrect_density",
        "Homo_sapiens\tE1\tR1\tpos\tF1\tAAAA\t-1.5\t-2.5",
        "Homo_sapiens\tE1\tR2\tneg\tF2\tBBBB\t-0.5\t-3.0",
    ]


def test_label_joins_the_chosen_conditions_and_dashes_spaces_and_underscores(tmp_path):
    result, out = _run_ms_prep(
        tmp_path,
        ["Homo sapiens,E1,R1,F1,AAAA,pos,Q Exactive,ethyl_acetate,-1.5,-2.5"],
        "--filter_by",
        "ionization_mode,instrument_type,extraction_method",
    )

    assert result.exit_code == 0, result.output
    assert (
        out.read_text().splitlines()[1].split("\t")[3] == "pos-Q-Exactive-ethyl-acetate"
    )


def test_a_row_without_a_chosen_condition_stops_the_script(tmp_path):
    result, out = _run_ms_prep(
        tmp_path,
        [
            "Homo sapiens,E1,R1,F1,AAAA,pos,,ethyl_acetate,-1.5,-2.5",
            "Homo sapiens,E1,R2,F2,BBBB,neg,Orbitrap,ethyl_acetate,-0.5,-3.0",
            "Homo sapiens,E1,R3,F3,CCCC,neg, ,ethyl_acetate,-0.5,-3.0",
        ],
        "--filter_by",
        "ionization_mode,instrument_type",
    )

    assert result.exit_code != 0
    assert "2 of 3 rows" in result.output
    assert "R1" in result.output and "R3" in result.output
    assert "R2" not in result.output
    assert not out.exists()
