"""Drive `prepare --plan` on a small LOTUS table and metadata table."""

import json

import pytest

@pytest.mark.parametrize(
    "name",
    [
        # Genus and species words, and every rank below the species.
        "Rosa canina",
        "Rosa canina subsp. dumetorum",
        "Rosa canina var. andegavensis",
        "Rosa canina f. glabra",
        # Both spellings of a hybrid, whichever spelling LOTUS has.
        "Prunus × yedoensis",
        "Prunus x yedoensis",
        "Prunus yedoensis",
        "Rosa × damascena",
        "Rosa x damascena",
        "× Rosa damascena",
        # A LOTUS organism name that is mapped to another species.
        "Rosa lutetiana",
        # An infraspecific organism name, in full.
        "Rosa magnifica var. magenta",
        # The species itself wins over the organism name that is mapped elsewhere.
        "Prunus avium",
    ],
)
def test_a_name_of_a_species_of_the_scope_selects_its_file(workspace, name):
    workspace.files({"run.mzML": name})

    workspace.plan()

    assert workspace.selected() == ["run.mzML"]
    assert workspace.dropped() == {}


@pytest.mark.parametrize(
    "name, reason",
    [
        ("Rosa gallica", "not in the taxonomy"),
        ("Rosa", "genus-only"),
        ("Rosa sp.", "genus-only"),
        ("Rosa 'Peace'", "genus-only"),
        ("Rubus vulgaris", "ambiguous"),
        # LOTUS maps only one variety of this name, which says nothing of the rest.
        ("Rosa magnifica", "not in the taxonomy"),
        ("Rosa magnifica var. alba", "not in the taxonomy"),
    ],
)
def test_a_file_without_one_species_is_dropped_with_its_reason(workspace, name, reason):
    workspace.files({"kept.mzML": "Rosa canina", "lost.mzML": name})

    output = workspace.plan()

    assert workspace.selected() == ["kept.mzML"]
    assert workspace.dropped() == {"lost.mzML": reason}
    assert f"1 {reason}" in output


def test_a_species_outside_the_scope_is_not_a_loss(workspace):
    workspace.files({"rose.mzML": "Rosa canina", "daisy.mzML": "Bellis perennis"})

    workspace.plan()

    assert workspace.selected() == ["rose.mzML"]
    assert workspace.dropped() == {}


def test_the_plan_counts_the_files_that_need_annotating(workspace):
    workspace.files(
        {
            "done.mzML": "Rosa canina",
            "new.mzML": "Rosa damascena",
            "newer.mzML": "Prunus avium",
            "gone.mzML": "Prunus avium",
            "lost.mzML": "Rosa",
        },
        missing=("gone.mzML",),
    )
    workspace.database.write_text("done.mzML\n")

    output = workspace.plan()

    assert "4 of 5 files" in output
    assert "2 files need annotating" in output
    assert workspace.dropped() == {
        "lost.mzML": "genus-only",
        "gone.mzML": "mzML missing from disk",
    }
    assert not any(word in output.lower() for word in ("hour", "minute", "estimate"))
    # A plan is not a preparation.
    assert not (workspace.inferences / "roses" / "settings.json").exists()


def test_the_scope_metadata_table_keeps_the_selected_rows_verbatim(workspace):
    workspace.files({"a.mzML": "Rosa canina"})
    header = 'filename\ttaxon_scientific_name\tcomment\r\n'
    kept = 'a.mzML\tRosa canina\t"two\nlines, and a \t tab" \r\n'
    other = "b.mzML\tBellis perennis\t  spaced  \r\n"
    last = "c.mzML\tPrunus avium\tno newline at the end"
    workspace.metadata.write_bytes((header + kept + other + last).encode())

    workspace.plan()

    table = workspace.inferences / "roses" / "metadata.tsv"
    assert table.read_bytes() == (header + kept + last).encode()


def test_the_overrides_are_recorded_and_the_name_alone_takes_them(workspace, tmp_path):
    workspace.files({"a.mzML": "Rosa canina"})
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    (elsewhere / "table.tsv").write_text(workspace.metadata.read_text())
    (elsewhere / "a.mzML").touch()
    database = elsewhere / "cluster.duckdb"
    database.write_text("a.mzML\n")

    result = workspace.prepare(
        "roses",
        "--taxon",
        "Rosaceae",
        "--plan",
        "--metadata",
        str(elsewhere / "table.tsv"),
        "--db",
        str(database),
    )

    assert result.exit_code == 0, result.output
    assert "0 files need annotating" in result.output
    request = json.loads((workspace.inferences / "roses" / "request.json").read_text())
    assert request["mass_spec"] == {
        "feature_probabilities": str(workspace.features),
        "metadata": str(elsewhere / "table.tsv"),
        "database": str(database),
    }
    resumed = workspace.prepare("roses", "--plan")
    assert resumed.exit_code == 0, resumed.output
    assert "0 files need annotating" in resumed.output
    # A full request with the default table replaces the record.
    other = workspace.prepare("roses", "--taxon", "Rosaceae", "--plan")
    assert other.exit_code == 0, other.output
    request = json.loads((workspace.inferences / "roses" / "request.json").read_text())
    assert request["mass_spec"]["metadata"] == str(workspace.metadata)


def test_the_plan_names_the_files_that_need_annotating(workspace):
    workspace.files({"done.mzML": "Rosa canina", "new.mzML": "Rosa damascena"})
    workspace.database.write_text("done.mzML\n")

    output = workspace.plan()

    listing = workspace.inferences / "roses" / "files_to_annotate.txt"
    assert listing.read_text() == "new.mzML\n"
    assert str(listing) in output


def test_a_scope_without_matching_files_suggests_lotus_only(workspace):
    workspace.files({"a.mzML": "Bellis perennis", "b.mzML": "Rosa"})

    result = workspace.prepare("roses", "--taxon", "Rosaceae", "--plan")

    assert result.exit_code != 0
    assert "--lotus-only" in result.output
    assert not (workspace.inferences / "roses").exists()


@pytest.mark.parametrize("option", ["--plan", "--db=x", "--filter-by=ionization_mode", "--max-log-ratio=3"])
def test_a_lotus_only_inference_takes_no_mass_spec_option(workspace, option):
    result = workspace.prepare(
        "roses", "--taxon", "Rosaceae", "--lotus-only", option
    )

    assert result.exit_code != 0
    assert not (workspace.inferences / "roses").exists()


def test_a_failing_annotate_stops_with_its_message(workspace):
    workspace.files({"a.mzML": "Rosa canina"})
    # The fake cannot read a directory as a database.
    workspace.database.mkdir()

    result = workspace.prepare("roses", "--taxon", "Rosaceae", "--plan")

    assert result.exit_code != 0
    assert "IsADirectoryError" in result.output
