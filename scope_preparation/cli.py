"""The command line of scope preparation. The pixi tasks are its only entry points."""

import click

from scope_preparation.feature_probabilities import FeatureProbabilitiesError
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
    help="Taxon above the species rank. The scope is every LOTUS species below it.",
)
@click.option(
    "--lotus-only",
    is_flag=True,
    help="Prepare without mass-spec data. Required until mass-spec preparation exists.",
)
@click.option(
    "--plan",
    "plan_only",
    is_flag=True,
    help=(
        "Only list the mzML files of the scope, those dropped and how many need "
        "annotating. Starts no SIRIUS."
    ),
)
@click.option(
    "--feature-probabilities",
    type=click.Path(),
    help="The feature-probabilities directory. Default: ../feature-probabilities.",
)
@click.option(
    "--metadata",
    type=click.Path(),
    help="The metadata table, next to its mzML files. Default: the one in mzml/ there.",
)
@click.option(
    "--db",
    "database",
    type=click.Path(),
    help="The annotation database. Default: db/database.duckdb there.",
)
def prepare_command(
    name: str,
    taxa: tuple[str, ...],
    lotus_only: bool,
    plan_only: bool,
    **sources: str | None,
) -> None:
    """Write the inference directory inferences/NAME.

    NAME alone finishes an interrupted preparation.
    """
    if len(taxa) > 1:
        raise click.UsageError("the scope is one taxon for now: give one --taxon")
    given = {key: value for key, value in sources.items() if value is not None}
    try:
        prepare(name, list(taxa), lotus_only, given, plan_only)
    except (PreparationError, ScopeError, FeatureProbabilitiesError) as error:
        raise click.ClickException(str(error)) from error


if __name__ == "__main__":
    cli()
