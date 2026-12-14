#include "mass_spec/filter_grid.h"
#include "coretools/Main/TError.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace {

TEST(FilterGrid, an_index_stands_for_its_bin_centre) {
	EXPECT_EQ(filter_grid::proba(0), 0.5 / 255.0);
	EXPECT_EQ(filter_grid::proba(254), 254.5 / 255.0);
	EXPECT_EQ(filter_grid::proba(127), 0.5);
	EXPECT_EQ(filter_grid::log_proba(127), std::log(0.5));
	EXPECT_EQ(filter_grid::log_one_minus_proba(127), std::log(0.5));
}

TEST(FilterGrid, the_grid_is_mirror_symmetric) {
	for (int i = 0; i <= 254; ++i) {
		const auto idx    = static_cast<uint8_t>(i);
		const auto mirror = static_cast<uint8_t>(254 - i);
		EXPECT_NEAR(filter_grid::proba(idx) + filter_grid::proba(mirror), 1.0, 1e-15) << i;
		EXPECT_NEAR(filter_grid::log_proba(idx), filter_grid::log_one_minus_proba(mirror), 1e-13)
		    << i;
	}
}

TEST(FilterGrid, every_log_is_finite) {
	for (int i = 0; i <= 254; ++i) {
		const auto idx = static_cast<uint8_t>(i);
		EXPECT_TRUE(std::isfinite(filter_grid::log_proba(idx))) << i;
		EXPECT_TRUE(std::isfinite(filter_grid::log_one_minus_proba(idx))) << i;
		EXPECT_NEAR(filter_grid::log_proba(idx), std::log(filter_grid::proba(idx)), 1e-12) << i;
	}
}

TEST(FilterGrid, a_larger_index_is_more_likely_to_pass) {
	for (int i = 0; i < 254; ++i) {
		EXPECT_GT(filter_grid::log_proba(static_cast<uint8_t>(i + 1)),
		          filter_grid::log_proba(static_cast<uint8_t>(i)));
		EXPECT_LT(filter_grid::log_one_minus_proba(static_cast<uint8_t>(i + 1)),
		          filter_grid::log_one_minus_proba(static_cast<uint8_t>(i)));
	}
}

using Pair = std::pair<double, double>;

double sum_of(const std::array<double, filter_grid::N_ENTRIES> &masses) {
	return std::accumulate(masses.begin(), masses.end(), 0.0);
}

TEST(FilterGridBetaPrior, the_masses_sum_to_one) {
	for (const auto &[a, b] : {Pair{0.5, 0.5}, Pair{0.2, 0.2}, Pair{1.0, 1.0}, Pair{0.3, 2.0},
	                           Pair{2.0, 5.0}}) {
		EXPECT_NEAR(sum_of(filter_grid::beta_bin_masses(a, b)), 1.0, 1e-7) << a << "," << b;
	}
}

TEST(FilterGridBetaPrior, under_a_symmetric_beta_the_masses_mirror) {
	for (const double a : {0.2, 0.5, 1.0, 3.0}) {
		const auto m = filter_grid::beta_bin_masses(a, a);
		for (std::size_t i = 0; i < m.size(); ++i) {
			EXPECT_NEAR(m[i], m[m.size() - 1 - i], 1e-9 * m[i]) << a << " " << i;
		}
	}
}

TEST(FilterGridBetaPrior, a_uniform_beta_gives_every_bin_the_same_mass) {
	for (const double mass : filter_grid::beta_bin_masses(1.0, 1.0)) {
		EXPECT_NEAR(mass, 1.0 / 255.0, 1e-10);
	}
}

TEST(FilterGridBetaPrior, the_log_masses_are_the_logs_of_the_masses) {
	const auto masses = filter_grid::beta_bin_masses(0.4, 1.5);
	const auto logs   = filter_grid::beta_log_bin_masses(0.4, 1.5);
	for (std::size_t i = 0; i < masses.size(); ++i) { EXPECT_DOUBLE_EQ(logs[i], std::log(masses[i])); }
}

// Reference values: scipy.special.betainc(a, b, 1/255) for the first bin, and
// scipy.special.betainc(b, a, 1/255) for the last, which by I_x(a,b) = 1 - I_{1-x}(b,a) is the mass
// above 254/255. SciPy 1.x, computed with `uv run --with scipy`.
TEST(FilterGridBetaPrior, the_end_bins_match_scipy) {
	struct Case {
		double a, b, first, last;
	};
	const Case cases[] = {
	    {0.5, 0.5, 0.03989277930546515, 0.03989277930546515},
	    {0.2, 0.2, 0.17381897828880868, 0.17381897828880868},
	    {0.3, 2.0, 0.24637015318976113, 3.0043484418090093e-06},
	    {2.0, 5.0, 0.00022827878277892913, 5.546624441687829e-12},
	};
	for (const auto &c : cases) {
		const auto m = filter_grid::beta_bin_masses(c.a, c.b);
		EXPECT_NEAR(m.front(), c.first, 1e-7 * c.first) << c.a << "," << c.b;
		EXPECT_NEAR(m.back(), c.last, 1e-7 * c.last) << c.a << "," << c.b;
	}
}

TEST(FilterGridBetaPrior, a_u_shaped_beta_puts_the_mass_at_the_ends) {
	for (const auto &[a, b] : {Pair{0.5, 0.5}, Pair{0.2, 0.2}, Pair{0.3, 0.7}}) {
		const auto m = filter_grid::beta_bin_masses(a, b);
		// The mode of a U shape is at one end and the antimode inside; masses fall from the ends
		// to the antimode (a < b: the antimode is left of the middle).
		const std::size_t anti = static_cast<std::size_t>(
		    std::min_element(m.begin(), m.end()) - m.begin());
		EXPECT_GT(anti, 0u);
		EXPECT_LT(anti, m.size() - 1);
		for (std::size_t i = 0; i < anti; ++i) { EXPECT_GT(m[i], m[i + 1]) << a << "," << b << i; }
		for (std::size_t i = anti; i + 1 < m.size(); ++i) {
			EXPECT_LT(m[i], m[i + 1]) << a << "," << b << " " << i;
		}
	}
}

TEST(FilterGridBetaPrior, invalid_parameters_are_rejected) {
	const double inf = std::numeric_limits<double>::infinity();
	const double nan = std::numeric_limits<double>::quiet_NaN();
	for (const auto &[a, b] : {Pair{0.0, 1.0}, Pair{1.0, 0.0}, Pair{-1.0, 1.0}, Pair{1.0, -0.5},
	                           Pair{nan, 1.0}, Pair{1.0, nan}, Pair{inf, 1.0}, Pair{1.0, inf}}) {
		EXPECT_THROW((void)filter_grid::beta_bin_masses(a, b), coretools::err::TError)
		    << a << "," << b;
	}
	for (const char *text : {"0,1", "1,0", "-1,1", "nan,1", "1,inf", "1", "1,2,3", "x,1"}) {
		EXPECT_THROW((void)filter_grid::parse_beta_parameters(text), coretools::err::TError) << text;
	}
	const auto [a, b] = filter_grid::parse_beta_parameters("0.2,3");
	EXPECT_EQ(a, 0.2);
	EXPECT_EQ(b, 3.0);
}

} // namespace
