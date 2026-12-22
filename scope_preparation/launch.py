"""Run the `acol` chain on a prepared inference. Each launch writes to its own directory."""

import fcntl
import itertools
import subprocess
import time
from pathlib import Path

from scope_preparation import settings

DEFAULT_ITERATIONS = 10_000
# `launch` runs in the pixi environment `prepare`. The build and `acol` need this one.
BUILD_ENVIRONMENT = "default"
# Release, LOTUS only.
PRESET = "release-l"


class LaunchError(Exception):
    """A launch that was refused, or a build or chain that failed."""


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
    status = subprocess.run(
        ["pixi", "run", "--manifest-path", manifest, "-e", BUILD_ENVIRONMENT, *command],
        cwd=cwd,
    ).returncode
    if status != 0:
        raise LaunchError(f"'{Path(command[0]).name}' failed with status {status}")


def _build() -> Path:
    """Compile the `acol` of `PRESET` and return its path."""
    # Two builds in one directory at once corrupt it, so launches build one after the other.
    with (settings.REPOSITORY / "CMakePresets.json").open() as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        _pixi_run("build", PRESET, cwd=settings.REPOSITORY)
    return settings.REPOSITORY / "build" / PRESET / "acol"


def acol_arguments(
    inference: str,
    launch_directory: Path,
    epsilon: dict,
    iterations: int,
    threads: int | None,
    seed: int | None,
) -> list[str]:
    """The arguments of `acol`. Every path is absolute, because `acol` records them."""
    data = settings.inference_dir(inference)
    options = {
        "out": launch_directory / settings.OUTPUT_PREFIX,
        "tree_species": data / settings.SPECIES_TREE,
        "tree_molecules": data / settings.MOLECULE_TREE,
        "lotus": data / settings.LOTUS_RECORDS,
        "species_paper_counts": data / settings.SPECIES_PAPER_COUNTS,
        "molecules_paper_counts": data / settings.MOLECULE_PAPER_COUNTS,
        "iterations": iterations,
        "epsilon_prior_parameters": f"{epsilon['prior_alpha']},{epsilon['prior_beta']}",
        "epsilon": epsilon["start"],
        # Without these two, `acol` takes every core and draws its own seed.
        "numThreads": threads,
        "fixedSeed": seed,
    }
    arguments = ["infer"]
    for name, value in options.items():
        if value is not None:
            arguments += [f"--{name}", str(value)]
    return arguments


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
    if not prepared["options"]["lotus_only"]:
        raise LaunchError("launching with mass-spec data is not available yet")
    if tau is not None or rho is not None:
        raise LaunchError(
            f"--tau and --rho belong to mass-spec data, and '{inference}' is LOTUS-only"
        )

    directory = _claim_directory(inference, launch_name)
    try:
        acol = _build()
    except BaseException:
        # Nothing was written, so the name stays free.
        directory.rmdir()
        raise

    arguments = acol_arguments(
        inference, directory, prepared["epsilon"], iterations, threads, seed
    )
    settings.write_json(
        directory / settings.LAUNCH_RECORD,
        {
            "preset": PRESET,
            "iterations": iterations,
            "threads": threads,
            "seed": seed,
            "acol_arguments": arguments,
        },
    )
    print(f"Launching in {directory}", flush=True)
    _pixi_run(str(acol), *arguments, cwd=directory)
    print(f"Finished {directory}")
    return directory
