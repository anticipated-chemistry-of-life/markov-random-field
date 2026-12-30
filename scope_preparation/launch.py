"""Run the `acol` chain on a prepared inference. Each launch writes to its own directory."""

import contextlib
import fcntl
import itertools
import os
import re
import signal
import subprocess
import time
import uuid
from dataclasses import dataclass
from pathlib import Path

from scope_preparation import ntfy, settings

DEFAULT_ITERATIONS = 10_000
# The unknown rate rho is an input, not an estimate (ADR-0018). The evidence ratios already hold
# the odds of the unknown molecule in the ground truth, and 1 keeps them (ADR-0022).
DEFAULT_RHO = 1.0
# `launch` runs in the pixi environment `prepare`. The build and `acol` need this one.
BUILD_ENVIRONMENT = "default"
# Release builds, without and with mass-spec data.
LOTUS_ONLY_PRESET = "release-l"
MASS_SPEC_PRESET = "release-lm"
# How much of the end of a log is read, and how much of one line of it an alert quotes. ntfy
# turns a message of 4,096 bytes into an attachment, and a character takes up to 4 bytes.
LOG_TAIL_BYTES = 65_536
LOG_LINE_CHARACTERS = 500
# Ctrl-C, a closed terminal and `kill` stop a launch.
STOP_SIGNALS = (signal.SIGINT, signal.SIGHUP, signal.SIGTERM)


class LaunchError(Exception):
    """A launch that was refused, or a build or chain that failed."""


class _CommandFailed(LaunchError):
    """A command under `pixi run` that did not succeed."""

    def __init__(self, name: str, status: int):
        # `pixi run` ends by the signal that ended its command, which gives a negative status.
        end = (
            f"was killed by {signal.Signals(-status).name}"
            if status < 0
            else f"failed with exit status {status}"
        )
        super().__init__(f"'{name}' {end}")
        self.status = status
        self.summary = f"{name} {end}."


class _Stopped(KeyboardInterrupt):
    """A signal that stops the launch."""

    def __init__(self, number: int):
        super().__init__(number)
        self.number = number


@contextlib.contextmanager
def _stopped_by_signals():
    """Raise `_Stopped` at the first signal that stops the launch. Later ones do nothing, so
    that they cannot cut short what the first one started. A signal that `launch` ignores
    already stays ignored, as SIGHUP does under `nohup`.
    """
    stopped = False

    def stop(number, frame):
        nonlocal stopped
        if not stopped:
            stopped = True
            raise _Stopped(number)

    previous = {
        number: signal.getsignal(number)
        for number in STOP_SIGNALS
        if signal.getsignal(number) != signal.SIG_IGN
    }
    try:
        for number in previous:
            signal.signal(number, stop)
        yield
    finally:
        for number, handler in previous.items():
            signal.signal(number, handler)


def _say(text: str) -> None:
    """Print `text`. A closed terminal takes no text, and that must not end the launch."""
    with contextlib.suppress(OSError):
        print(text, flush=True)


def _prepared(inference: str) -> dict:
    """The settings of a complete preparation."""
    directory = settings.inference_dir(inference)
    if not directory.is_dir():
        raise LaunchError(f"there is no inference '{inference}' at {directory}")
    path = directory / settings.SETTINGS
    if not path.exists():
        raise LaunchError(
            f"the preparation of {directory} is incomplete. "
            f"Finish it with: pixi run prepare {inference}"
        )
    return settings.read_json(path)


def _claim_directory(inference: str, launch: str | None) -> Path:
    """Create the directory of a new launch. Without a name, the start time names it.

    `mkdir` creates or fails in one step, so two launches never get the same directory.
    """
    settings.launches_dir(inference).mkdir(exist_ok=True)
    if launch is not None:
        directory = settings.launch_dir(inference, launch)
        try:
            directory.mkdir()
        except FileExistsError:
            raise LaunchError(
                f"{directory} exists, and nothing was written. Choose another --launch."
            ) from None
        return directory
    start = time.strftime("%Y%m%d-%H%M%S")
    for number in itertools.count(1):
        launch = start if number == 1 else f"{start}-{number}"
        directory = settings.launch_dir(inference, launch)
        try:
            directory.mkdir()
        except FileExistsError:
            continue
        return directory


def _pixi_run(*command: str, cwd: Path) -> None:
    """Run `command`, a task or a program, in the environment that builds `acol`.

    A plain `pixi run` from inside a task stays in the environment of that task.
    """
    manifest = settings.REPOSITORY / "pixi.toml"
    process = subprocess.Popen(
        ["pixi", "run", "--manifest-path", manifest, "-e", BUILD_ENVIRONMENT, *command],
        cwd=cwd,
    )
    try:
        status = process.wait()
    except _Stopped as stop:
        # A terminal signals the program under `pixi` too. A signal to `launch` alone does
        # not reach it, so send it on; `pixi` passes it to the program and waits for its end.
        process.send_signal(stop.number)
        process.wait()
        raise
    if status != 0:
        raise _CommandFailed(Path(command[0]).name, status)


def _build(preset: str) -> Path:
    """Compile the `acol` of `preset` and return its path."""
    # Two builds in one directory at once corrupt it, so launches build one after the other.
    with (settings.REPOSITORY / "CMakePresets.json").open() as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        _pixi_run("build", preset, cwd=settings.REPOSITORY)
    return settings.REPOSITORY / "build" / preset / "acol"


@dataclass(frozen=True)
class _Notification:
    """Where a launch and its `acol` send their notifications, and under which name and id."""

    server: str
    topic: str
    run_name: str
    run_id: str

    def acol_options(self) -> dict[str, str]:
        return {
            "ntfy_topic": self.topic,
            "ntfy_server": self.server,
            "run_name": self.run_name,
            "run_id": self.run_id,
        }

    @property
    def silent_alert(self) -> str:
        """The sequence id of the "went silent" alert, which `acol` schedules
        (src/ntfy/report.h)."""
        return f"{self.run_id}-silent"


def _notification(inference: str, launch: str) -> _Notification | None:
    """The notification settings of a launch. Without a topic there are none."""
    topic = settings.ntfy_topic()
    if topic is None:
        return None
    return _Notification(
        server=settings.ntfy_server(),
        topic=topic,
        run_name=f"{inference} / {launch}",
        # Keeps the notifications of two launches on one topic apart.
        run_id=uuid.uuid4().hex,
    )


def _log_line(path: Path) -> str | None:
    """The last error line of the end of the log at `path`, or else its last line with text.
    Both come without colour and indentation.

    The line after an error of `acol` only says that it terminated with errors.
    """
    try:
        with path.open("rb") as log:
            log.seek(max(0, log.seek(0, os.SEEK_END) - LOG_TAIL_BYTES))
            tail = log.read().decode(errors="replace")
    except OSError:
        return None
    last = None
    for line in reversed(tail.splitlines()):
        # Terminal escape sequences, then any other character that does not print.
        line = re.sub(r"\x1b\[[0-?]*[ -/]*[@-~]", "", line)
        line = "".join(c for c in line if c.isprintable() or c == "\t").strip()
        # The list and conclusion symbols of the log of `acol`.
        line = line.removeprefix("- ").removeprefix("-> ")
        if line.startswith("ERROR:"):
            return line
        last = last or line or None
    return last


def _cancel_silent_alert(notification: _Notification | None) -> None:
    """Delete the "went silent" alert of an `acol` that the user stopped."""
    if notification is None:
        return
    _say("Cancelling the 'went silent' alert.")
    ntfy.cancel(notification.server, notification.topic, notification.silent_alert)


def _alert_crash(
    notification: _Notification | None, failure: _CommandFailed, log: Path
) -> None:
    """Tell the topic that `acol` crashed. Without a topic, nothing is sent. The alert
    replaces the "went silent" alert.

    `launch` does this and not `acol`, which cannot report a segmentation fault or an
    out-of-memory kill.
    """
    if notification is None:
        return
    body = failure.summary
    line = _log_line(log)
    if line is not None:
        if len(line) > LOG_LINE_CHARACTERS:
            line = line[:LOG_LINE_CHARACTERS] + "…"
        # An error line says itself what it is.
        body += "\n" + (line if line.startswith("ERROR:") else f"Last log line: {line}")
    ntfy.replace(
        notification.server,
        notification.topic,
        notification.silent_alert,
        title=f"{notification.run_name} · crashed",
        message=body,
        priority=ntfy.HIGH_PRIORITY,
        tags=["rotating_light"],
    )


def acol_arguments(
    inference: str,
    launch_directory: Path,
    epsilon: dict,
    iterations: int,
    threads: int | None,
    seed: int | None,
    tau: float | None,
    rho: float | None,
    notification: _Notification | None,
) -> list[str]:
    """The arguments of `acol`. Every path is absolute, because `acol` records them.

    `tau` and `rho` are None for a LOTUS-only inference.
    """
    data = settings.inference_dir(inference)
    options = {
        "out": launch_directory / settings.OUTPUT_PREFIX,
        "tree_species": data / settings.SPECIES_TREE,
        "tree_molecules": data / settings.MOLECULE_TREE,
        "lotus": data / settings.LOTUS_RECORDS,
        "species_paper_counts": data / settings.SPECIES_PAPER_COUNTS,
        "molecules_paper_counts": data / settings.MOLECULE_PAPER_COUNTS,
        "ms_data": None if tau is None else data / settings.MS_DATA,
        "ms_outside_rate": tau,
        "ms_unknown_rate": rho,
        "iterations": iterations,
        "epsilon_prior_parameters": f"{epsilon['prior_alpha']},{epsilon['prior_beta']}",
        "epsilon": epsilon["start"],
        # Without these two, `acol` takes every core and draws its own seed.
        "numThreads": threads,
        "fixedSeed": seed,
        **({} if notification is None else notification.acol_options()),
    }
    arguments = ["infer"]
    for name, value in options.items():
        if value is not None:
            arguments += [f"--{name}", str(value)]
    return arguments


@_stopped_by_signals()
def launch(
    inference: str,
    launch_name: str | None,
    iterations: int,
    threads: int | None,
    seed: int | None,
    tau: float | None,
    rho: float | None,
) -> Path:
    prepared = _prepared(inference)
    if prepared["options"]["lotus_only"]:
        preset = LOTUS_ONLY_PRESET
        if tau is not None or rho is not None:
            raise LaunchError(
                f"--tau and --rho belong to mass-spec data, and '{inference}' is LOTUS-only"
            )
    else:
        preset = MASS_SPEC_PRESET
        if tau is None:
            raise LaunchError(
                f"'{inference}' has mass-spec data, so give the outside rate with --tau. "
                "No data set measures the outside rate tau (ADR-0020), so it has no "
                'default. model_validation/README.md, "Inputs for real data", gives the '
                "procedure for choosing it."
            )
        if rho is None:
            rho = DEFAULT_RHO

    directory = _claim_directory(inference, launch_name)
    try:
        acol = _build(preset)
    except BaseException:
        # Nothing was written, so the name stays free.
        directory.rmdir()
        raise

    notification = _notification(inference, directory.name)
    arguments = acol_arguments(
        inference,
        directory,
        prepared["epsilon"],
        iterations,
        threads,
        seed,
        tau,
        rho,
        notification,
    )
    settings.write_json(
        directory / settings.LAUNCH_RECORD,
        {
            "preset": preset,
            "iterations": iterations,
            "threads": threads,
            "seed": seed,
            "tau": tau,
            "rho": rho,
            "acol_arguments": arguments,
        },
    )
    print(f"Launching in {directory}", flush=True)
    try:
        try:
            _pixi_run(str(acol), *arguments, cwd=directory)
        except _CommandFailed as failure:
            # An interrupt is the user stopping the launch, not a crash. Ctrl-C also reaches
            # `launch`, which may see that `acol` ended before it sees its own interrupt.
            # SIGHUP and SIGTERM to `acol` alone are a crash: an out-of-memory daemon sends
            # SIGTERM. When they stop the launch, `launch` receives them too.
            if failure.status == -signal.SIGINT:
                _cancel_silent_alert(notification)
            else:
                log = directory / f"{settings.OUTPUT_PREFIX}.log"
                _alert_crash(notification, failure, log)
            raise
    except KeyboardInterrupt:
        _cancel_silent_alert(notification)
        raise
    print(f"Finished {directory}")
    return directory
