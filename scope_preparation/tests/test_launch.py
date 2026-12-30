"""Drive `launch` on a prepared inference, with a fake `pixi` in place of the build and `acol`."""

import json
import os
import re
import sys
from pathlib import Path

import pytest
from click.testing import CliRunner

from scope_preparation.cli import cli

# Records every call. `FAKE_BUILD_STATUS` and `FAKE_ACOL_STATUS` set the exit status.
FAKE_PIXI = f"""#!{sys.executable}
import json, os, sys

with open(os.environ["FAKE_PIXI_LOG"], "a") as log:
    log.write(json.dumps(sys.argv[1:]) + "\\n")
status = "FAKE_ACOL_STATUS" if "infer" in sys.argv else "FAKE_BUILD_STATUS"
sys.exit(int(os.environ.get(status, "0")))
"""

LOTUS_ONLY = {
    "scope": {"taxa": ["Rosaceae"]},
    "options": {"lotus_only": True},
    "epsilon": {"prior_alpha": 4, "prior_beta": 1360000.0, "start": 2.95e-06},
}

WITH_MASS_SPEC = {**LOTUS_ONLY, "options": {"lotus_only": False}}

REPOSITORY = Path(__file__).resolve().parents[2]


@pytest.fixture
def launch(tmp_path):
    tools = tmp_path / "bin"
    tools.mkdir()
    (tools / "pixi").write_text(FAKE_PIXI)
    (tools / "pixi").chmod(0o755)
    log = tmp_path / "pixi.log"
    inferences = tmp_path / "inferences"
    (inferences / "rosaceae").mkdir(parents=True)
    (inferences / "rosaceae" / "settings.json").write_text(json.dumps(LOTUS_ONLY))
    env = {
        "ACOL_INFERENCES_DIR": str(inferences),
        "PATH": f"{tools}{os.pathsep}{os.environ['PATH']}",
        "FAKE_PIXI_LOG": str(log),
        # None unsets a variable that the shell of the person running the tests may have.
        "ACOL_NTFY_TOPIC": None,
        "ACOL_NTFY_SERVER": None,
    }

    def run(*arguments: str, **fake):
        return CliRunner().invoke(cli, ["launch", *arguments], env={**env, **fake})

    run.inference = inferences / "rosaceae"
    run.launches = inferences / "rosaceae" / "launches"
    run.calls = lambda: (
        [json.loads(line) for line in log.read_text().splitlines()]
        if log.exists()
        else []
    )
    return run


def _options(call: list[str]) -> dict[str, str]:
    """The `--name value` pairs of one `acol` call."""
    arguments = call[call.index("infer") + 1 :]
    return dict(zip(arguments[::2], arguments[1::2], strict=True))


def test_a_launch_builds_the_lotus_only_release_and_runs_it(launch):
    result = launch("rosaceae", "--launch", "pilot")

    assert result.exit_code == 0, result.output
    build, acol = launch.calls()
    in_the_build_environment = [
        "run",
        "--manifest-path",
        str(REPOSITORY / "pixi.toml"),
        "-e",
        "default",
    ]
    assert build == [*in_the_build_environment, "build", "release-l"]
    assert acol[:7] == [
        *in_the_build_environment,
        str(REPOSITORY / "build/release-l/acol"),
        "infer",
    ]
    inference = launch.inference
    assert _options(acol) == {
        "--out": str(launch.launches / "pilot" / "acol"),
        "--tree_species": str(inference / "species.tsv"),
        "--tree_molecules": str(inference / "molecules.tsv"),
        "--lotus": str(inference / "lotus.tsv"),
        "--species_paper_counts": str(inference / "species_paper_counts.tsv"),
        "--molecules_paper_counts": str(inference / "molecules_paper_counts.tsv"),
        "--iterations": "10000",
        "--epsilon_prior_parameters": "4,1360000.0",
        "--epsilon": "2.95e-06",
    }


def test_iterations_threads_and_seed_are_set_per_launch_and_recorded(launch):
    result = launch(
        "rosaceae", "--launch", "pilot",
        "--iterations", "20", "--threads", "3", "--seed", "7",
    )  # fmt: skip

    assert result.exit_code == 0, result.output
    options = _options(launch.calls()[-1])
    assert options["--iterations"] == "20"
    assert options["--numThreads"] == "3"
    assert options["--fixedSeed"] == "7"
    record = json.loads((launch.launches / "pilot" / "launch.json").read_text())
    assert (record["iterations"], record["threads"], record["seed"]) == (20, 3, 7)
    assert record["preset"] == "release-l"
    assert record["acol_arguments"] == launch.calls()[-1][6:]


def test_a_relative_inferences_directory_gives_acol_absolute_paths(
    launch, monkeypatch
):
    monkeypatch.chdir(launch.inference.parents[1])

    result = launch("rosaceae", "--launch", "pilot", ACOL_INFERENCES_DIR="inferences")

    assert result.exit_code == 0, result.output
    options = _options(launch.calls()[-1])
    assert options["--out"] == str(launch.launches / "pilot" / "acol")
    assert options["--lotus"] == str(launch.inference / "lotus.tsv")


def test_launches_without_a_name_do_not_share_a_directory(launch):
    first = launch("rosaceae")
    second = launch("rosaceae")

    assert (first.exit_code, second.exit_code) == (0, 0), second.output
    outputs = [_options(call)["--out"] for call in launch.calls() if "infer" in call]
    assert len(set(outputs)) == 2
    assert {str(path / "acol") for path in launch.launches.iterdir()} == set(outputs)


def test_an_existing_launch_is_not_overwritten(launch):
    out = launch.launches / "pilot"
    out.mkdir(parents=True)
    (out / "acol_Y_posterior.txt").write_text("an earlier result\n")

    result = launch("rosaceae", "--launch", "pilot")

    assert result.exit_code != 0
    assert "pilot" in result.output
    assert [path.name for path in out.iterdir()] == ["acol_Y_posterior.txt"]
    assert launch.calls() == []


@pytest.mark.parametrize("name", ["..", "a/b", ""])
def test_a_launch_name_is_one_directory_name(launch, name):
    result = launch("rosaceae", "--launch", name)

    assert result.exit_code != 0
    assert launch.calls() == []


def test_a_missing_inference_is_refused(launch):
    result = launch("roses")

    assert result.exit_code != 0
    assert "no inference 'roses'" in result.output
    assert launch.calls() == []


def test_an_incomplete_preparation_is_refused(launch):
    (launch.inference / "settings.json").unlink()

    result = launch("rosaceae")

    assert result.exit_code != 0
    assert "pixi run prepare rosaceae" in result.output
    assert not launch.launches.exists()
    assert launch.calls() == []


@pytest.mark.parametrize("option", ["--tau", "--rho"])
def test_a_lotus_only_inference_takes_no_mass_spec_rate(launch, option):
    result = launch("rosaceae", option, "0.1")

    assert result.exit_code != 0
    assert "LOTUS-only" in result.output
    assert not launch.launches.exists()
    assert launch.calls() == []


def _with_mass_spec(launch):
    (launch.inference / "settings.json").write_text(json.dumps(WITH_MASS_SPEC))


def test_a_mass_spec_inference_is_launched_with_the_release_of_both_sources(launch):
    _with_mass_spec(launch)

    result = launch("rosaceae", "--launch", "pilot", "--tau", "0.1")

    assert result.exit_code == 0, result.output
    build, acol = launch.calls()
    assert build[-2:] == ["build", "release-lm"]
    assert acol[5] == str(REPOSITORY / "build/release-lm/acol")
    options = _options(acol)
    assert options["--lotus"] == str(launch.inference / "lotus.tsv")
    assert options["--ms_data"] == str(launch.inference / "ms_data.tsv")
    assert options["--ms_outside_rate"] == "0.1"
    assert options["--ms_unknown_rate"] == "1.0"
    record = json.loads((launch.launches / "pilot" / "launch.json").read_text())
    assert (record["preset"], record["tau"], record["rho"]) == ("release-lm", 0.1, 1.0)


def test_rho_is_set_per_launch_and_recorded(launch):
    _with_mass_spec(launch)

    result = launch("rosaceae", "--launch", "pilot", "--tau", "0", "--rho", "2.5")

    assert result.exit_code == 0, result.output
    options = _options(launch.calls()[-1])
    assert (options["--ms_outside_rate"], options["--ms_unknown_rate"]) == ("0.0", "2.5")
    record = json.loads((launch.launches / "pilot" / "launch.json").read_text())
    assert (record["tau"], record["rho"]) == (0.0, 2.5)


def test_a_mass_spec_inference_is_not_launched_without_tau(launch):
    _with_mass_spec(launch)

    result = launch("rosaceae", "--rho", "2.5")

    assert result.exit_code != 0
    assert "--tau" in result.output
    assert "No data set measures" in result.output
    assert 'model_validation/README.md, "Inputs for real data"' in result.output
    assert not launch.launches.exists()
    assert launch.calls() == []


@pytest.mark.parametrize(
    "rates", [("--tau", "-0.1"), ("--tau", "0.1", "--rho", "0")]
)
def test_a_rate_that_acol_refuses_is_refused_before_the_build(launch, rates):
    _with_mass_spec(launch)

    result = launch("rosaceae", *rates)

    assert result.exit_code != 0
    assert not launch.launches.exists()
    assert launch.calls() == []


def test_a_failing_acol_fails_the_command_and_keeps_its_directory(launch):
    result = launch("rosaceae", "--launch", "pilot", FAKE_ACOL_STATUS="3")

    assert result.exit_code != 0
    assert "status 3" in result.output
    assert (launch.launches / "pilot" / "launch.json").exists()


def test_a_failing_build_leaves_the_launch_name_free(launch):
    result = launch("rosaceae", "--launch", "pilot", FAKE_BUILD_STATUS="1")

    assert result.exit_code != 0
    assert len(launch.calls()) == 1
    assert not (launch.launches / "pilot").exists()


NOTIFICATION_OPTIONS = {"--ntfy_topic", "--ntfy_server", "--run_name", "--run_id"}


def test_without_a_topic_acol_gets_no_notification_option(launch):
    result = launch("rosaceae", "--launch", "pilot", ACOL_NTFY_SERVER="http://127.0.0.1:1")

    assert result.exit_code == 0, result.output
    assert NOTIFICATION_OPTIONS.isdisjoint(_options(launch.calls()[-1]))


def test_with_a_topic_acol_gets_it_with_the_name_and_an_id_of_the_launch(launch):
    first = launch("rosaceae", "--launch", "tau-0.1", ACOL_NTFY_TOPIC="my-topic")
    second = launch("rosaceae", "--launch", "tau-0.2", ACOL_NTFY_TOPIC="my-topic")

    assert (first.exit_code, second.exit_code) == (0, 0), second.output
    one, two = [_options(call) for call in launch.calls() if "infer" in call]
    assert one["--ntfy_topic"] == "my-topic"
    assert one["--ntfy_server"] == "https://ntfy.sh"
    assert one["--run_name"] == "rosaceae / tau-0.1"
    assert two["--run_name"] == "rosaceae / tau-0.2"
    # `acol` takes 1 to 48 of these characters.
    assert re.fullmatch(r"[-_A-Za-z0-9]{1,48}", one["--run_id"])
    assert one["--run_id"] != two["--run_id"]


def test_the_ntfy_server_can_be_overridden(launch):
    result = launch(
        "rosaceae",
        ACOL_NTFY_TOPIC="my-topic",
        ACOL_NTFY_SERVER="http://127.0.0.1:8080",
    )

    assert result.exit_code == 0, result.output
    assert _options(launch.calls()[-1])["--ntfy_server"] == "http://127.0.0.1:8080"
