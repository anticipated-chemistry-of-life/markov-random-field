"""The command line of scope preparation. The pixi tasks are its only entry points."""

import click

from scope_preparation.feature_probabilities import FeatureProbabilitiesError
from scope_preparation.mass_spec import CONDITIONS, MassSpecError
from scope_preparation.prepare import PreparationError, prepare
from scope_preparation.scope import ScopeError


def _inference_name(context: click.Context, parameter: click.Parameter, name: str):
    if name in ("", ".", "..") or "/" in name:
        raise click.BadParameter("the name must be one directory name")
    return name


def _filter_conditions(
    context: click.Context, parameter: click.Parameter, value: str | None
) -> list[str] | None:
    if value is None:
        return None
    conditions = [c.strip() for c in value.split(",")]
    unknown = [c for c in conditions if c not in CONDITIONS]
    if unknown:
        raise click.BadParameter(
            f"unknown condition(s) {', '.join(map(repr, unknown))}; "
            f"choose from {', '.join(CONDITIONS)}."
        )
    return conditions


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
    help="Prepare without mass-spec data.",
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
@click.option(
    "--filter-by",
    callback=_filter_conditions,
    help=(
        "Comma-separated acquisition conditions that make up the filter label, from "
        f"{', '.join(CONDITIONS)}. Default: ionization_mode."
    ),
)
@click.option(
    "--max-log-ratio",
    type=click.FloatRange(min=0, min_open=True),
    help=(
        "Cap on log_correct_density - log_incorrect_density, in nats. A row above it gets "
        "log_incorrect_density raised to log_correct_density minus the cap. Default: no cap."
    ),
)
def prepare_command(
    name: str,
    taxa: tuple[str, ...],
    everything: bool,
    lotus_only: bool,
    plan_only: bool,
    filter_by: list[str] | None,
    max_log_ratio: float | None,
    **sources: str | None,
) -> None:
    """Write the inference directory inferences/NAME.

    NAME alone finishes an interrupted preparation.
    """
    if taxa and everything:
        raise click.UsageError("give --all or --taxon, not both")
    given = {key: value for key, value in sources.items() if value is not None}
    try:
        choices = {"filter_by": filter_by, "max_log_ratio": max_log_ratio}
        choices = {key: value for key, value in choices.items() if value is not None}
        prepare(name, list(taxa), everything, lotus_only, given, plan_only, choices)
    except (
        PreparationError,
        ScopeError,
        FeatureProbabilitiesError,
        MassSpecError,
    ) as error:
        raise click.ClickException(str(error)) from error


if __name__ == "__main__":
    cli()
