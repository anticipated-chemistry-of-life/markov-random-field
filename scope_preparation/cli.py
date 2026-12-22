"""The command line of scope preparation. The pixi tasks are its only entry points."""

import click

from scope_preparation.prepare import PreparationError, prepare
from scope_preparation.scope import ScopeError


def _inference_name(context: click.Context, parameter: click.Parameter, name: str):
    if name in ("", ".", "..") or "/" in name:
        raise click.BadParameter("the name must be one directory name")
    return name


@click.group()
def cli() -> None:
    pass


@cli.command("prepare")
@click.argument("name", callback=_inference_name)
@click.option(
    "--taxon",
    "taxa",
    multiple=True,
    help="Taxon of any rank, as NAME or RANK:NAME; repeat for several. The scope is every "
    "LOTUS species of these taxa.",
)
@click.option(
    "--all",
    "everything",
    is_flag=True,
    help="The scope is every LOTUS species.",
)
@click.option(
    "--lotus-only",
    is_flag=True,
    help="Prepare without mass-spec data. Required until mass-spec preparation exists.",
)
def prepare_command(
    name: str, taxa: tuple[str, ...], everything: bool, lotus_only: bool
) -> None:
    """Write the inference directory inferences/NAME.

    NAME alone finishes an interrupted preparation.
    """
    if taxa and everything:
        raise click.UsageError("give --all or --taxon, not both")
    # A new preparation and a new scope need the flag. The name alone takes what was recorded.
    if (taxa or everything) and not lotus_only:
        raise click.UsageError(
            "mass-spec preparation is not available yet: pass --lotus-only"
        )
    try:
        prepare(name, list(taxa), everything, lotus_only)
    except (PreparationError, ScopeError) as error:
        raise click.ClickException(str(error)) from error


if __name__ == "__main__":
    cli()
