"""The command line of scope preparation. The pixi tasks are its only entry points."""

import click

from scope_preparation.launch import DEFAULT_ITERATIONS, LaunchError, launch
from scope_preparation.prepare import PreparationError, prepare
from scope_preparation.scope import ScopeError


def _directory_name(context: click.Context, parameter: click.Parameter, name: str | None):
    if name is not None and (name in ("", ".", "..") or "/" in name):
        raise click.BadParameter("the name must be one directory name")
    return name


@click.group()
def cli() -> None:
    pass


@cli.command("prepare")
@click.argument("name", callback=_directory_name)
@click.option(
    "--taxon",
    "taxa",
    multiple=True,
    help="Taxon above the species rank. The scope is every LOTUS species below it.",
)
@click.option(
    "--lotus-only",
    is_flag=True,
    help="Prepare without mass-spec data. Required until mass-spec preparation exists.",
)
def prepare_command(name: str, taxa: tuple[str, ...], lotus_only: bool) -> None:
    """Write the inference directory inferences/NAME.

    NAME alone finishes an interrupted preparation.
    """
    if len(taxa) > 1:
        raise click.UsageError("the scope is one taxon for now: give one --taxon")
    # A new preparation and a new scope need the flag. The name alone takes what was recorded.
    if taxa and not lotus_only:
        raise click.UsageError(
            "mass-spec preparation is not available yet: pass --lotus-only"
        )
    try:
        prepare(name, list(taxa), lotus_only)
    except (PreparationError, ScopeError) as error:
        raise click.ClickException(str(error)) from error


@cli.command("launch")
@click.argument("name", callback=_directory_name)
@click.option(
    "--launch",
    "launch_name",
    callback=_directory_name,
    help="Name of this launch. The default is its start time.",
)
@click.option(
    "--iterations",
    type=click.IntRange(min=1),
    default=DEFAULT_ITERATIONS,
    show_default=True,
)
@click.option("--threads", type=click.IntRange(min=1), help="The default is every core.")
@click.option("--seed", type=click.IntRange(min=0), help="The default is a new seed.")
@click.option("--tau", type=float, help="Outside rate. Mass-spec data only.")
@click.option("--rho", type=float, help="Unknown rate. Mass-spec data only.")
def launch_command(
    name: str,
    launch_name: str | None,
    iterations: int,
    threads: int | None,
    seed: int | None,
    tau: float | None,
    rho: float | None,
) -> None:
    """Run the chain on the prepared inference NAME.

    The output goes to inferences/NAME/launches/LAUNCH/.
    """
    try:
        launch(name, launch_name, iterations, threads, seed, tau, rho)
    except LaunchError as error:
        raise click.ClickException(str(error)) from error


if __name__ == "__main__":
    cli()
