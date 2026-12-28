"""Generate a validation scenario whose field owes nothing to the C++ binary.

Both trees are active. Each is sampled by one pass down its own nodes — root from
the stationary distribution, then every node given its parent, leaves included —
and the field is a noisy AND of the two leaf blocks. Nothing is neutralised: the
reference is exact with both trees running (see ADR-0005).

    uv run python simulate_independent.py --seed 42
    bash <scenario>/rung1_pin_field_and_states.sh
    uv run python validate_independent.py <scenario> rung1_pin_field_and_states
"""

import pathlib

import click

from src.independent.mass_spec import (
    FILTER_PROBA_PRIOR_PARAMETERS,
    LAYOUTS,
    MassSpecOptions,
    parse_filter_prior,
)
from src.independent.scenario import (
    OUTSIDE_CONTRAST_NAME,
    OUTSIDE_SUFFIX,
    ScenarioConfig,
    build_scenario,
    g0_suffix,
    rungs_of,
    topk_suffix,
)


@click.command()
@click.option("--seed", type=int, default=42, show_default=True)
@click.option(
    "--number_of_species",
    type=int,
    default=255,
    show_default=True,
    help="Nodes in the species tree (2^k - 1).",
)
@click.option(
    "--number_of_molecules",
    type=int,
    default=255,
    show_default=True,
    help="Nodes in the molecules tree (2^k - 1).",
)
@click.option("--mean_log_nu", type=float, default=-0.5, show_default=True)
@click.option(
    "--var_log_nu",
    type=float,
    default=0.25,
    show_default=True,
    help="Variance, not standard deviation.",
)
@click.option(
    "--error_probability",
    type=float,
    default=0.05,
    show_default=True,
    help="Omega: the rate a tree field cell is corrupted before the AND, in (0, 0.5).",
)
@click.option(
    "--epsilon",
    type=float,
    default=0.05,
    show_default=True,
    help="Simple error model per-cell flip probability.",
)
@click.option("--gamma", type=float, default=1.1, show_default=True)
@click.option(
    "--error_rate",
    type=float,
    default=0.001,
    show_default=True,
    help="LOTUS probability of a record for an absent pair.",
)
@click.option("--iterations", type=int, default=10_000, show_default=True)
@click.option(
    "--burnin",
    type=int,
    default=1_000,
    show_default=True,
    help="Iterations per burn-in round.",
)
@click.option("--n_burnin_rounds", type=int, default=10, show_default=True)
@click.option(
    "--true_branch_lengths",
    is_flag=True,
    help="Start the chain on the true branch lengths instead of flat ones.",
)
@click.option(
    "--mass_spec",
    "layout",
    type=click.Choice(sorted(LAYOUTS)),
    default=None,
    help="Add simulated mass-spec data (LOTUS+MS) in this layout: dense is two runs "
    "per species leaf, sparse is eight species with one run each, two_filter is one "
    "negative and one positive run per species leaf, each filter with its own filter "
    "probabilities. The rungs then run on the 'lm' build.",
)
@click.option(
    "--filter_proba_prior_parameters",
    default=None,
    help="With --mass_spec: parameters 'a,b' of the Beta prior on a filter probability "
    "(finite, > 0). Each filter index is drawn from its bin masses on the byte grid, and "
    "the rung scripts pass the pair to acol. Default 0.5,0.5, acol's own.",
)
@click.option(
    "--outside_pool",
    type=click.IntRange(min=0),
    default=0,
    show_default=True,
    help="With --mass_spec: the number of outside molecules (ADR-0020), which have no "
    "leaf in the tree. Each is detected per run at the p_o that makes outside features "
    "twice the molecule features, and decoy rows draw from the leaves and the pool "
    "together. The reported scenario uses 4 times the molecule leaves. 0 is none, and "
    "leaves the scenario as it was.",
)
@click.option(
    "--g0_draw_shape",
    type=click.FloatRange(min=1.0),
    default=None,
    help="With --mass_spec: draw wrong scores from Beta(A, 3) and take the Beta(1, 3) density "
    "as the g0 of the likelihood ratio. 1 is the correct non-flat incorrect density (suffix "
    "_g0beta13). Above 1, decoys score higher than that g0 says: the distortion sweep uses 1.25, "
    "1.5 and 2 (suffix _g0sweep_a<A>). Unset keeps the flat density.",
)
@click.option(
    "--top_k",
    type=click.IntRange(min=1),
    default=None,
    help="With --mass_spec and --outside_pool: SIRIUS-style Top-k. Each feature draws a pool "
    "of N_f structures, N_f log-normal with median 40 and the spread that cuts 15% of the "
    "features, and lists the top min(N_f, K) by score. The densities of the likelihood ratio are "
    "histograms fit on the listed rows of a calibration set. The report uses 200 (suffix "
    "_topk<K>). Unset lists every proposed structure.",
)
@click.option(
    "--topk_no_cut",
    is_flag=True,
    help="Ablation of --top_k: list the whole pool (suffix _nocut).",
)
@click.option(
    "--topk_true_densities",
    is_flag=True,
    help="Ablation of --top_k: take the densities the scores are drawn from, not the "
    "fitted histograms (suffix _truedens).",
)
@click.option(
    "--out",
    type=click.Path(),
    default=None,
    help="Output directory (default: independent_y_s<n>_m<n>_seed<seed>).",
)
def main(out: str | None, layout: str | None, **kwargs) -> None:
    """Write a complete scenario: truth, observations, and per-rung run scripts."""
    if (
        kwargs["outside_pool"]
        or kwargs["g0_draw_shape"] is not None
        or kwargs["top_k"] is not None
    ) and not layout:
        raise click.UsageError("--outside_pool, --g0_draw_shape and --top_k need --mass_spec.")
    if kwargs["filter_proba_prior_parameters"] is not None and not layout:
        raise click.UsageError("--filter_proba_prior_parameters needs --mass_spec.")
    try:
        prior = (
            parse_filter_prior(kwargs["filter_proba_prior_parameters"])
            if kwargs["filter_proba_prior_parameters"] is not None
            else FILTER_PROBA_PRIOR_PARAMETERS
        )
        ms_options = MassSpecOptions(
            filter_proba_prior_parameters=prior,
            outside_pool=kwargs["outside_pool"],
            g0_draw_shape=kwargs["g0_draw_shape"],
            top_k=kwargs["top_k"],
            topk_cut=not kwargs["topk_no_cut"],
            fit_densities=not kwargs["topk_true_densities"],
        )
    except ValueError as error:
        raise click.UsageError(str(error)) from error
    config = ScenarioConfig(
        seed=kwargs["seed"],
        n_species_nodes=kwargs["number_of_species"],
        n_molecule_nodes=kwargs["number_of_molecules"],
        mean_log_nu=kwargs["mean_log_nu"],
        var_log_nu=kwargs["var_log_nu"],
        error_probability=kwargs["error_probability"],
        epsilon=kwargs["epsilon"],
        gamma=kwargs["gamma"],
        error_rate=kwargs["error_rate"],
        iterations=kwargs["iterations"],
        burnin=kwargs["burnin"],
        n_burnin_rounds=kwargs["n_burnin_rounds"],
        true_branch_lengths=kwargs["true_branch_lengths"],
        mass_spec=LAYOUTS[layout] if layout else None,
        ms_options=ms_options,
    )

    if out is None:
        out = (
            f"independent_y_s{config.n_species_nodes}"
            f"_m{config.n_molecule_nodes}_seed{config.seed}"
        )
        if layout:
            out += f"_ms_{layout}"
        if config.ms_options.outside_pool:
            out += OUTSIDE_SUFFIX
        if config.ms_options.g0_draw_shape is not None:
            out += g0_suffix(config.ms_options.g0_draw_shape)
        if config.ms_options.top_k is not None:
            out += topk_suffix(
                config.ms_options.top_k,
                config.ms_options.topk_cut,
                config.ms_options.fit_densities,
            )
    path = pathlib.Path(out)
    meta = build_scenario(path, config)

    click.echo(f"Scenario written to {path.resolve()}")
    click.echo(
        f"  {meta['n_species_leaves']} x {meta['n_molecule_leaves']} field, "
        f"{meta['field_ones_fraction']:.1%} present "
        f"(the two adjusted rates predict {meta['expected_field_ones_fraction']:.1%})"
    )
    click.echo(
        f"  tree fields {meta['species_tree_field_ones_fraction']:.1%} and "
        f"{meta['molecule_tree_field_ones_fraction']:.1%} present, "
        f"omega {meta['error_probability']}"
    )
    click.echo(
        f"  {meta['n_species_branches']} species branches and "
        f"{meta['n_molecule_branches']} molecule branches, budgets "
        f"{sum(meta['species_bins'])} and {sum(meta['molecule_bins'])}"
    )
    click.echo(
        f"  {meta['lotus_records']} LOTUS records, "
        f"{meta['simple_data_disagreements']} simple-error disagreements"
    )
    if "mass_spec" in meta:
        ms = meta["mass_spec"]
        click.echo(
            f"  {ms['layout']} mass spec: {ms['n_runs']} runs of "
            f"{ms['n_species_with_runs']} species, {ms['n_features']} features "
            f"({ms['n_unknown_features']} unknown), lambda "
            f"{ms['expected_features_per_run']:.2f}, rho {ms['unknown_rate']:.4g}"
        )
        if "outside_pool" in ms:
            click.echo(
                f"  outside pool {ms['outside_pool']}: {ms['n_outside_features']} outside "
                f"features, p_o {ms['outside_detection']:.4g}, true tau {ms['outside_rate']:.4g}"
            )
        if "g0_draw_shape" in ms:
            click.echo(
                f"  wrong scores Beta({ms['g0_draw_shape']:g}, 3), log g0 written as Beta(1, 3)"
            )
        if "top_k" in ms:
            click.echo(
                f"  top {ms['top_k']} of pools with median {ms['pool_median']:g}: "
                f"{ms['n_cut_features']} features cut, {ms['n_truths_below_k']} truths below k"
            )
    if not meta["true_branch_lengths"]:
        click.echo("  branch lengths start flat: the chain has to find them")
    click.echo("\nRun in order, stopping at the first failure:")
    for name, _, _, _ in rungs_of(config):
        if name == OUTSIDE_CONTRAST_NAME:
            click.echo("\nThe contrast, rung 3 at tau = 0, is a separate run:")
        click.echo(
            f"  bash {path}/{name}.sh && "
            f"uv run python validate_independent.py {path} {name}"
        )


if __name__ == "__main__":
    main()
