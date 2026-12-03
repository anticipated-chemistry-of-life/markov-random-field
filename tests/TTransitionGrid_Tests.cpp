// Properties of one clique's two-state process, discretised onto the bin grid.
//
// The C++ half of the transition-matrix checks in model_validation/tests/test_independent.py. The
// Python reference derives the same quantities from the closed form; these ask the shipped code
// directly, which until TTransitionGrid was pulled out of TClique took a full MCMC run to reach.

#include "tree/branch/TBinGrid.h"
#include "tree/branch/TTransitionGrid.h"
#include "gtest/gtest.h"

#include <armadillo>
#include <cmath>
#include <vector>

namespace {

// Matches ProgramOptions::BRANCH_LENGTHS_BINS, so the numbers here are the ones production runs on.
constexpr size_t N_BINS = 50;

// The grid size the characterisation values were frozen at. Independent of the production default:
// the frozen numbers pin the formula, and the formula is the same at every grid size.
constexpr size_t FROZEN_N_BINS = 10;

const std::vector<double> ALPHAS = {0.0, 0.0001, 0.05, 0.3, 0.5, 0.72, 0.95};
const std::vector<double> NUS    = {0.05, 0.6, 3.0};

/// P(child = to | parent = from) after time `t`, from a *numerical* matrix exponential of the
/// generator.
///
/// This is deliberately the other route to the same number: TTransitionGrid evaluates the closed
/// form and walks the grid by multiplication, while this calls armadillo's expmat at `t` directly.
/// Keeping expmat here rather than in the implementation is what preserves the cross-check after
/// the closed-form swap -- had both sides used the same formula, the comparison would be vacuous.
double numerical_expm(double alpha, double nu, double t, bool from, bool to) {
	arma::mat generator(2, 2);
	generator(0, 0) = (-alpha) * nu;
	generator(0, 1) = alpha * nu;
	generator(1, 0) = (1.0 - alpha) * nu;
	generator(1, 1) = (alpha - 1.0) * nu;

	// expmat returns a lazy expression; materialise it before indexing.
	const arma::mat exponential = arma::expmat(generator * t);
	return exponential(static_cast<arma::uword>(from), static_cast<arma::uword>(to));
}

double closed_form_expm(double alpha, double nu, double t, bool from, bool to) {
	const double exp_nu_t = std::exp(-nu * t);
	arma::mat generator(2, 2);
	generator(0, 0) = 1.0 - alpha * (1.0 - exp_nu_t);
	generator(0, 1) = alpha * (1.0 - exp_nu_t);
	generator(1, 0) = (1.0 - alpha) * (1.0 - exp_nu_t);
	generator(1, 1) = alpha - alpha * exp_nu_t + exp_nu_t;

	return generator(static_cast<arma::uword>(from), static_cast<arma::uword>(to));
}

} // namespace

// --------------------------------------------------------------------------
// Every bin's matrix is a transition matrix
// --------------------------------------------------------------------------

TEST(TransitionGrid, rows_are_distributions) {
	const TBinGrid bins(N_BINS);
	for (const double alpha : ALPHAS) {
		for (const double nu : NUS) {
			const TTransitionGrid grid(alpha, nu, bins);
			for (size_t bin = 0; bin < N_BINS; ++bin) {
				for (const bool from : {false, true}) {
					const double to_zero = grid.probability(bin, from, false);
					const double to_one  = grid.probability(bin, from, true);
					EXPECT_GE(to_zero, 0.0);
					EXPECT_GE(to_one, 0.0);
					EXPECT_NEAR(to_zero + to_one, 1.0, 1e-12)
					    << "alpha " << alpha << " nu " << nu << " bin " << bin;
				}
			}
		}
	}
}

TEST(TransitionGrid, the_stationary_distribution_is_preserved) {
	const TBinGrid bins(N_BINS);
	for (const double alpha : ALPHAS) {
		for (const double nu : NUS) {
			const TTransitionGrid grid(alpha, nu, bins);
			for (size_t bin = 0; bin < N_BINS; ++bin) {
				// (1-alpha, alpha) P = (1-alpha, alpha)
				const double one = (1.0 - alpha) * grid.probability(bin, false, true) +
				                   alpha * grid.probability(bin, true, true);
				EXPECT_NEAR(one, alpha, 1e-12)
				    << "alpha " << alpha << " nu " << nu << " bin " << bin;
			}
		}
	}
}

TEST(TransitionGrid, a_long_branch_forgets_the_parent) {
	// Still below the stationary short-circuit at the longest bin (12 * 1.94 < 25), so this
	// exercises the real recursion.
	const TBinGrid bins(N_BINS);
	const double alpha = 0.3;
	const TTransitionGrid grid(alpha, 12.0, bins);

	const size_t longest = N_BINS - 1;
	EXPECT_NEAR(grid.probability(longest, false, true), alpha, 1e-9);
	EXPECT_NEAR(grid.probability(longest, true, true), alpha, 1e-9);
}

// --------------------------------------------------------------------------
// The grid against an independent route to the same numbers
// --------------------------------------------------------------------------

TEST(TransitionGrid, the_recursion_matches_a_numerical_matrix_exponential_at_every_bin_centre) {
	// The grid reaches bin k by multiplying its way up from bin 0, never by evaluating anything at
	// bin k's own branch length -- see docs/adr/0003. The two routes must nonetheless agree, and
	// this is what says so.
	const TBinGrid bins(N_BINS);
	for (const double alpha : ALPHAS) {
		for (const double nu : NUS) {
			const TTransitionGrid grid(alpha, nu, bins);
			for (size_t bin = 0; bin < N_BINS; ++bin) {
				const double t = bins.grid_branch_length(bin);
				for (const bool from : {false, true}) {
					for (const bool to : {false, true}) {
						EXPECT_NEAR(grid.probability(bin, from, to),
						            numerical_expm(alpha, nu, t, from, to), 1e-12)
						    << "alpha " << alpha << " nu " << nu << " bin " << bin << " from "
						    << from << " to " << to;
					}
				}
			}
		}
	}
}

TEST(TransitionGrid, close_form_vs_numerical) {
	const std::vector<double> branch_lengths = {0.0, 0.1, 0.2, 0.3, 0.5, 0.9, 1.5, 100.0};
	for (const double alpha : ALPHAS) {
		for (const double nu : NUS) {
			for (const double t : branch_lengths) {
				for (const bool from : {false, true}) {
					for (const bool to : {false, true}) {
						EXPECT_NEAR(closed_form_expm(alpha, nu, t, from, to),
						            numerical_expm(alpha, nu, t, from, to), 1e-12)
						    << "alpha " << alpha << " nu " << nu << " branch " << t << " from "
						    << from << " to " << to;
					}
				}
			}
		}
	}
}
// --------------------------------------------------------------------------
// Characterisation
// --------------------------------------------------------------------------

TEST(TransitionGrid, the_grid_still_produces_the_values_it_was_extracted_with) {
	// Frozen output of the grid as it stood when TTransitionGrid was pulled out of TClique, at the
	// 1e-12 tolerance the closed-form swap was accepted under.
	//
	// The property tests above say the grid is *a* correct two-state process. This says it is the
	// *same* one as before, which is a different claim: a change to the bin-centre offset or to
	// Delta = 2 / (n_bins + 1) would keep every property intact while moving every number. Only
	// P(child = 1 | parent = 0) is stored -- rows sum to 1 and the stationary identity fixes the
	// other row, so this one column pins the whole grid.
	struct TCase {
		double alpha;
		double nu;
		std::array<double, FROZEN_N_BINS> zero_to_one;
	};

	const std::vector<TCase> cases = {
	    {0.3,
		 0.6,
		 {0.015925360119753394, 0.045284786560594203, 0.071609883990938039, 0.095214253651003,
		  0.11637908574794986, 0.13535650917179232, 0.15237259501448408, 0.16763004967200512,
		  0.18131062961138589, 0.19357730656890382}},
	    {0.72,
		 3.0,
		 {0.17186372157825092, 0.40231211921281163, 0.53587500486256756, 0.61328515223698543,
		  0.65815039221272897, 0.68415331077513786, 0.69922403755892049, 0.70795870344830125,
		  0.71302112607022905, 0.7159551962599271}},
	    {0.05,
		 0.05,
		 {0.0002267569800781577, 0.00067719048037584439, 0.0011235476873504568,
		  0.0015658654902814817, 0.0020041804446109257, 0.0024385287749646434,
		  0.0028689463781460534, 0.0032954688261028764, 0.0037181313688671169,
		  0.0041369689374679552}},
	};

	const TBinGrid bins(FROZEN_N_BINS);
	for (const auto &one : cases) {
		const TTransitionGrid grid(one.alpha, one.nu, bins);
		for (size_t bin = 0; bin < FROZEN_N_BINS; ++bin) {
			EXPECT_NEAR(grid.probability(bin, false, true), one.zero_to_one[bin], 1e-12)
			    << "alpha " << one.alpha << " nu " << one.nu << " bin " << bin;
		}
	}
}

// --------------------------------------------------------------------------
// Neutrality (ADR-0001)
// --------------------------------------------------------------------------

TEST(TransitionGrid, neutral_parameters_give_exactly_uninformative_rows) {
	// The assumption the whole independent-field validation rests on: past the short-circuit at
	// every bin, with alpha 0.5, every row is exactly (0.5, 0.5) -- not approximately. That needs
	// nu * Delta / 2 > 25, so nu large against the shortest bin.
	const TBinGrid bins(N_BINS);
	const double neutral_nu = std::exp(8.0);
	ASSERT_GT(neutral_nu * bins.grid_branch_length(0), 25.0);
	const TTransitionGrid grid(0.5, neutral_nu, bins);

	for (size_t bin = 0; bin < N_BINS; ++bin) {
		for (const bool from : {false, true}) {
			for (const bool to : {false, true}) {
				EXPECT_DOUBLE_EQ(grid.probability(bin, from, to), 0.5)
				    << "bin " << bin << " from " << from << " to " << to;
			}
		}
	}
}

TEST(TransitionGrid, the_short_circuit_is_stationary_for_any_alpha) {
	const TBinGrid bins(N_BINS);
	const double alpha = 0.72;
	const TTransitionGrid grid(alpha, std::exp(8.0), bins);

	for (size_t bin = 0; bin < N_BINS; ++bin) {
		EXPECT_DOUBLE_EQ(grid.probability(bin, false, true), alpha);
		EXPECT_DOUBLE_EQ(grid.probability(bin, true, true), alpha);
		EXPECT_DOUBLE_EQ(grid.probability(bin, false, false), 1.0 - alpha);
		EXPECT_DOUBLE_EQ(grid.probability(bin, true, false), 1.0 - alpha);
	}
}

TEST(TransitionGrid, the_short_circuit_is_seamless_at_every_bin) {
	// The threshold is on nu * t, so each bin crosses it at its own nu. Crossing it must be
	// continuous at every bin: the dropped decay term is exp(-25) ~ 1.4e-11.
	const TBinGrid bins(N_BINS);
	const double alpha = 0.4;
	for (size_t bin = 0; bin < N_BINS; ++bin) {
		const double crossing = 25.0 / bins.grid_branch_length(bin);
		const TTransitionGrid just_below(alpha, crossing * (1.0 - 1e-9), bins);
		const TTransitionGrid just_above(alpha, crossing * (1.0 + 1e-9), bins);
		for (const bool from : {false, true}) {
			EXPECT_NEAR(just_below.probability(bin, from, true),
			            just_above.probability(bin, from, true), 1e-10)
			    << "bin " << bin;
			EXPECT_DOUBLE_EQ(just_above.probability(bin, from, true), alpha) << "bin " << bin;
		}
	}
}

TEST(TransitionGrid, only_the_bins_past_the_threshold_are_stationary) {
	// One grid, walked below nu * t = 25 and stationary above it: the short bins still remember
	// the parent.
	const TBinGrid bins(N_BINS);
	const double alpha = 0.4;
	const double nu    = 40.0;
	const TTransitionGrid grid(alpha, nu, bins);
	for (size_t bin = 0; bin < N_BINS; ++bin) {
		const double t = bins.grid_branch_length(bin);
		if (nu * t > 25.0) {
			EXPECT_DOUBLE_EQ(grid.probability(bin, true, true), alpha) << "bin " << bin;
		} else {
			EXPECT_NEAR(grid.probability(bin, true, true), numerical_expm(alpha, nu, t, true, true),
			            1e-12)
			    << "bin " << bin;
		}
	}
	// 0.4 + 0.6 * exp(-40 / 51) ~ 0.67, where the stationary row would say 0.4.
	EXPECT_GT(grid.probability(0, true, true), alpha + 0.2) << "bin 0 should not be stationary";
}

// --------------------------------------------------------------------------
// The stationary distribution the roots are drawn from
// --------------------------------------------------------------------------

TEST(TransitionGrid, stationary_is_the_two_state_distribution) {
	const TBinGrid bins(N_BINS);
	for (const double alpha : ALPHAS) {
		const TTransitionGrid grid(alpha, 0.6, bins);
		EXPECT_DOUBLE_EQ(grid.stationary(true), alpha);
		EXPECT_DOUBLE_EQ(grid.stationary(false), 1.0 - alpha);
		EXPECT_DOUBLE_EQ(grid.stationary(true) + grid.stationary(false), 1.0);
		EXPECT_DOUBLE_EQ(grid.alpha(), alpha);
	}
}
