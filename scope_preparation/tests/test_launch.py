"""Drive `launch` on a prepared inference, with a fake `pixi` in place of the build and `acol`."""

import json
import os
import re
import signal
import socket
import subprocess
import sys
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest
from click.testing import CliRunner

from scope_preparation.cli import cli

# Records every call. `FAKE_BUILD_STATUS` and `FAKE_ACOL_STATUS` set the exit status. A negative
# status ends the fake by that signal, as `pixi run` ends when its program dies by one.
# `acol` copies `FAKE_ACOL_LOG` to its log. `FAKE_CTRL_C` interrupts the whole
# process group, as a terminal does, and outlives the interrupt to exit with the status.
# `FAKE_STOP` sends that signal to the whole group, or with `FAKE_STOP_ALONE` to `launch` only.
# `acol` dies by it unless it was ignored already. A chain that goes on writes `FAKE_SURVIVED`.
# `FAKE_STOP_AGAIN` sends the signal to the group once more, after `acol` has ended.
FAKE_PIXI = f"""#!{sys.executable}
import json, os, signal, sys, time

with open(os.environ["FAKE_PIXI_LOG"], "a") as log:
    log.write(json.dumps(sys.argv[1:]) + "\\n")
status = "FAKE_ACOL_STATUS" if "infer" in sys.argv else "FAKE_BUILD_STATUS"
if "infer" in sys.argv:
    if "FAKE_ACOL_LOG" in os.environ:
        with open(sys.argv[sys.argv.index("--out") + 1] + ".log", "wb") as log:
            with open(os.environ["FAKE_ACOL_LOG"], "rb") as content:
                log.write(content.read())
    if "FAKE_STOP" in os.environ:
        number = int(os.environ["FAKE_STOP"])
        if "FAKE_STOP_AGAIN" in os.environ and os.fork() == 0:
            for ignored in (signal.SIGINT, signal.SIGHUP, signal.SIGTERM):
                signal.signal(ignored, signal.SIG_IGN)
            time.sleep(1)
            os.killpg(0, number)
            os._exit(0)
        if signal.getsignal(number) != signal.SIG_IGN:
            signal.signal(number, signal.SIG_DFL)
        time.sleep(0.5)
        if "FAKE_STOP_ALONE" in os.environ:
            os.kill(os.getppid(), number)
        else:
            os.killpg(0, number)
        time.sleep(3)
        open(os.environ["FAKE_SURVIVED"], "w").close()
    if "FAKE_CTRL_C" in os.environ:
        signal.signal(signal.SIGINT, signal.SIG_IGN)
        os.killpg(0, signal.SIGINT)
elif "FAKE_CTRL_C_IN_BUILD" in os.environ:
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    os.killpg(0, signal.SIGINT)
status = int(os.environ.get(status, "0"))
if status < 0:
    if -status != signal.SIGKILL:
        signal.signal(-status, signal.SIG_DFL)
    os.kill(os.getpid(), -status)
sys.exit(status)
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
    run.env = env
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


class _Ntfy(BaseHTTPRequestHandler):
    def do_POST(self):
        body = self.rfile.read(int(self.headers["Content-Length"]))
        self.server.messages.append(json.loads(body))
        self.send_response(self.server.status)
        self.end_headers()

    def do_DELETE(self):
        self.server.cancellations.append(self.path)
        self.send_response(self.server.status)
        self.end_headers()

    def log_message(self, *arguments):
        pass


@pytest.fixture
def ntfy(launch, monkeypatch):
    """A local server in place of ntfy, which `launch` is pointed at."""
    monkeypatch.setenv("no_proxy", "127.0.0.1")
    server = ThreadingHTTPServer(("127.0.0.1", 0), _Ntfy)
    server.messages = []
    server.cancellations = []
    # The pause for ntfy to store a scheduled message, which the local server does not need.
    monkeypatch.setattr("scope_preparation.ntfy.SETTLE_SECONDS", 0)
    server.status = 200
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    launch.env["ACOL_NTFY_TOPIC"] = "my-topic"
    launch.env["ACOL_NTFY_SERVER"] = f"http://127.0.0.1:{server.server_port}"
    yield server
    server.shutdown()
    server.server_close()


@pytest.fixture
def acol_log(tmp_path):
    """A file with the content of the log that the fake `acol` writes."""

    def write(content: str | bytes) -> str:
        path = tmp_path / "fake_acol.log"
        path.write_bytes(content.encode() if isinstance(content, str) else content)
        return str(path)

    return write


# How `acol` ends its log after an error, copied from a run on a missing tree file.
FAILED_LOG = """\
      - Writing output to prefix './acol' (argument 'out').

ERROR: Was not able to open file nope.tsv. Does the file exist?

   - Writing output file './acol.parameters'.
   - acol terminated with errors in 0 seconds!
"""


def test_a_failing_acol_sends_one_alert_with_its_status_and_the_error_of_its_log(
    launch, ntfy, acol_log
):
    result = launch(
        "rosaceae", "--launch", "pilot",
        FAKE_ACOL_STATUS="1", FAKE_ACOL_LOG=acol_log(FAILED_LOG),
    )  # fmt: skip

    assert result.exit_code == 1, result.output
    [alert] = ntfy.messages
    assert alert["topic"] == "my-topic"
    assert alert["title"] == "rosaceae / pilot · crashed"
    assert alert["priority"] == 4
    assert alert["message"] == (
        "acol failed with exit status 1.\n"
        "ERROR: Was not able to open file nope.tsv. Does the file exist?"
    )


def test_without_an_error_the_alert_quotes_the_last_line_without_colour(
    launch, ntfy, acol_log
):
    log = "- Running MCMC chain:\n   - \x1b[31macol stopped\x1b[0m\n\n"

    launch("rosaceae", FAKE_ACOL_STATUS="3", FAKE_ACOL_LOG=acol_log(log))

    [alert] = ntfy.messages
    assert alert["message"] == "acol failed with exit status 3.\nLast log line: acol stopped"


@pytest.mark.parametrize(
    "number, name",
    [(signal.SIGSEGV, "SIGSEGV"), (signal.SIGKILL, "SIGKILL")],
)
def test_an_acol_killed_by_a_signal_sends_the_alert(launch, ntfy, acol_log, number, name):
    result = launch(
        "rosaceae", "--launch", "pilot",
        FAKE_ACOL_STATUS=str(-number), FAKE_ACOL_LOG=acol_log("burn-in 3\n"),
    )  # fmt: skip

    assert result.exit_code == 1, result.output
    [alert] = ntfy.messages
    assert alert["message"] == f"acol was killed by {name}.\nLast log line: burn-in 3"


@pytest.mark.parametrize("log", [None, "", "\n  \n\x1b[0m\n"])
def test_an_alert_without_a_log_line_gives_the_status_alone(launch, ntfy, acol_log, log):
    fake = {} if log is None else {"FAKE_ACOL_LOG": acol_log(log)}

    launch("rosaceae", "--launch", "pilot", FAKE_ACOL_STATUS="3", **fake)

    [alert] = ntfy.messages
    assert alert["message"] == "acol failed with exit status 3."


@pytest.mark.parametrize(
    "log",
    [b"first\n" + b"x" * 200_000, b"first\n" + "ρ".encode() * 5_000, b"\xff\xfe" * 5_000],
)
def test_a_long_or_undecodable_last_line_keeps_the_alert_within_the_limit(
    launch, ntfy, acol_log, log
):
    launch(
        "rosaceae", "--launch", "pilot", FAKE_ACOL_STATUS="3", FAKE_ACOL_LOG=acol_log(log)
    )

    [alert] = ntfy.messages
    assert alert["message"].startswith("acol failed with exit status 3.\nLast log line: ")
    assert alert["message"].endswith("…")
    # ntfy turns a longer message into an attachment.
    assert len(alert["message"].encode()) < 4096


def _silent_alert(launch) -> str:
    """The sequence id of the alert that `acol` of the latest launch schedules."""
    return f"{_options(launch.calls()[-1])['--run_id']}-silent"


def test_a_crash_alert_replaces_the_went_silent_alert(launch, ntfy):
    launch("rosaceae", "--launch", "pilot", FAKE_ACOL_STATUS="3")

    [alert] = ntfy.messages
    assert alert["sequence_id"] == _silent_alert(launch)
    assert "delay" not in alert
    assert ntfy.cancellations == []


def test_a_successful_launch_sends_no_alert(launch, ntfy):
    result = launch("rosaceae", "--launch", "pilot")

    assert result.exit_code == 0, result.output
    assert ntfy.messages == []
    # `acol` cancels its own alert.
    assert ntfy.cancellations == []


def test_a_failed_build_and_a_refused_launch_send_nothing(launch, ntfy):
    build = launch("rosaceae", "--launch", "pilot", FAKE_BUILD_STATUS="1")
    refused = launch("rosaceae", "--tau", "0.1")

    assert (build.exit_code, refused.exit_code) == (1, 1)
    assert ntfy.messages == []


def test_without_a_topic_a_crash_sends_nothing(launch, ntfy):
    result = launch("rosaceae", FAKE_ACOL_STATUS="3", ACOL_NTFY_TOPIC=None)

    assert result.exit_code == 1
    assert ntfy.messages == []


@pytest.mark.parametrize("status", [403, 500, 302])
def test_a_rejected_alert_is_a_warning(launch, ntfy, status):
    ntfy.status = status

    result = launch("rosaceae", "--launch", "pilot", FAKE_ACOL_STATUS="3")

    assert result.exit_code == 1
    assert "WARNING" in result.output
    assert f"HTTP status {status}" in result.output
    assert "status 3" in result.output


def _closed_port() -> str:
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        return f"http://127.0.0.1:{probe.getsockname()[1]}"


@pytest.mark.parametrize("server", [_closed_port(), "no-scheme"])
def test_an_unreachable_server_is_a_warning(launch, ntfy, server):
    result = launch(
        "rosaceae", "--launch", "pilot", FAKE_ACOL_STATUS="3", ACOL_NTFY_SERVER=server
    )

    assert result.exit_code == 1
    assert "WARNING" in result.output
    assert "'acol' failed with exit status 3" in result.output


def _launch_in_its_own_process_group(launch, **fake) -> subprocess.CompletedProcess:
    env = {**os.environ, **launch.env, **fake}
    return subprocess.run(
        [sys.executable, "-m", "scope_preparation.cli", "launch", "rosaceae"],
        cwd=REPOSITORY,
        env={name: value for name, value in env.items() if value is not None},
        start_new_session=True,
        capture_output=True,
        text=True,
        timeout=60,
    )


# `acol` dies by the interrupt, or fails before `launch` handles its own.
@pytest.mark.parametrize("status", [-signal.SIGINT, -signal.SIGABRT, 1])
def test_ctrl_c_cancels_the_went_silent_alert_and_sends_no_alert(launch, ntfy, status):
    result = _launch_in_its_own_process_group(
        launch, FAKE_CTRL_C="1", FAKE_ACOL_STATUS=str(status)
    )

    assert result.returncode == 1, result.stderr
    assert "Aborted" in result.stderr
    assert ntfy.messages == []
    assert ntfy.cancellations == [f"/my-topic/{_silent_alert(launch)}"]


def test_an_acol_that_is_interrupted_alone_only_cancels(launch, ntfy):
    result = launch("rosaceae", FAKE_ACOL_STATUS=str(-signal.SIGINT))

    assert result.exit_code == 1
    assert ntfy.messages == []
    assert ntfy.cancellations == [f"/my-topic/{_silent_alert(launch)}"]


def test_ctrl_c_during_the_build_sends_nothing(launch, ntfy):
    result = _launch_in_its_own_process_group(launch, FAKE_CTRL_C_IN_BUILD="1")

    assert result.returncode == 1, result.stderr
    assert "Aborted" in result.stderr
    assert (ntfy.messages, ntfy.cancellations) == ([], [])


def test_ctrl_c_without_a_topic_sends_nothing(launch, ntfy):
    launch.env["ACOL_NTFY_TOPIC"] = None

    result = _launch_in_its_own_process_group(
        launch, FAKE_CTRL_C="1", FAKE_ACOL_STATUS=str(-signal.SIGINT)
    )

    assert result.returncode == 1, result.stderr
    assert (ntfy.messages, ntfy.cancellations) == ([], [])


def _launch_and_stop(launch, tmp_path, number, **fake) -> subprocess.CompletedProcess:
    """A launch in its own process group, which the fake `acol` stops with `number`."""
    return _launch_in_its_own_process_group(
        launch,
        FAKE_STOP=str(int(number)),
        FAKE_SURVIVED=str(tmp_path / "survived"),
        **fake,
    )


@pytest.mark.parametrize("number", [signal.SIGINT, signal.SIGHUP, signal.SIGTERM])
@pytest.mark.parametrize("alone", [False, True])
def test_a_stopped_launch_ends_the_chain_and_cancels_the_alert(
    launch, ntfy, tmp_path, number, alone
):
    fake = {"FAKE_STOP_ALONE": "1"} if alone else {}

    result = _launch_and_stop(launch, tmp_path, number, **fake)

    assert result.returncode == 1, result.stderr
    assert not (tmp_path / "survived").exists()
    assert ntfy.messages == []
    assert ntfy.cancellations == [f"/my-topic/{_silent_alert(launch)}"]


@pytest.mark.parametrize("number", [signal.SIGINT, signal.SIGHUP, signal.SIGTERM])
def test_a_second_stop_does_not_lose_the_cancellation(launch, ntfy, tmp_path, number):
    result = _launch_and_stop(launch, tmp_path, number, FAKE_STOP_AGAIN="1")

    assert result.returncode == 1, result.stderr
    assert ntfy.cancellations == [f"/my-topic/{_silent_alert(launch)}"]


def test_a_launch_under_nohup_ignores_a_hangup(launch, ntfy, tmp_path):
    previous = signal.signal(signal.SIGHUP, signal.SIG_IGN)
    try:
        result = _launch_and_stop(launch, tmp_path, signal.SIGHUP)
    finally:
        signal.signal(signal.SIGHUP, previous)

    assert result.returncode == 0, result.stderr
    assert (tmp_path / "survived").exists()
    assert (ntfy.messages, ntfy.cancellations) == ([], [])


def test_a_closed_terminal_cancels_the_alert(launch, ntfy, tmp_path):
    env = {
        **os.environ,
        **launch.env,
        "FAKE_STOP": str(int(signal.SIGHUP)),
        "FAKE_SURVIVED": str(tmp_path / "survived"),
    }
    with subprocess.Popen(
        [sys.executable, "-m", "scope_preparation.cli", "launch", "rosaceae"],
        cwd=REPOSITORY,
        env={name: value for name, value in env.items() if value is not None},
        start_new_session=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    ) as process:
        assert process.stdout.readline().startswith(b"Launching in ")
        # From now on, every write of `launch` fails, as to a terminal that is gone.
        process.stdout.close()
        process.wait(timeout=60)

    assert ntfy.cancellations == [f"/my-topic/{_silent_alert(launch)}"]


@pytest.mark.parametrize("status", [403, 500])
def test_a_rejected_cancellation_is_a_warning(launch, ntfy, status):
    ntfy.status = status

    result = launch("rosaceae", FAKE_ACOL_STATUS=str(-signal.SIGINT))

    assert result.exit_code == 1
    assert "WARNING" in result.output
    assert f"HTTP status {status}" in result.output
