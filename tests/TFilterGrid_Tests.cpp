#include "mass_spec/filter_grid.h"
#include "gtest/gtest.h"
#include <cmath>
#include <limits>

namespace {

TEST(FilterGrid, an_index_stands_for_that_index_over_255) {
	EXPECT_EQ(filter_grid::proba(0), 0.0);
	EXPECT_EQ(filter_grid::proba(51), 0.2);
	EXPECT_EQ(filter_grid::proba(254), 254.0 / 255.0);
	EXPECT_EQ(filter_grid::proba(255), 1.0);
}

TEST(FilterGrid, the_logs_agree_with_the_probability_to_nine_digits) {
	for (int i = 1; i <= 254; ++i) {
		const auto idx = static_cast<uint8_t>(i);
		const double p = filter_grid::proba(idx);
		EXPECT_NEAR(filter_grid::log_proba(idx), std::log(p), 1e-8) << i;
		EXPECT_NEAR(filter_grid::log_one_minus_proba(idx), std::log(1.0 - p), 1e-8) << i;
	}
}

TEST(FilterGrid, an_impossible_event_has_the_lowest_finite_log) {
	constexpr double lowest = std::numeric_limits<double>::lowest();
	EXPECT_EQ(filter_grid::log_proba(0), lowest);
	EXPECT_EQ(filter_grid::log_one_minus_proba(0), 0.0);
	EXPECT_EQ(filter_grid::log_one_minus_proba(255), lowest);
}

TEST(FilterGrid, a_larger_index_is_more_likely_to_pass) {
	for (int i = 1; i < 255; ++i) {
		EXPECT_GT(filter_grid::log_proba(static_cast<uint8_t>(i + 1)),
		          filter_grid::log_proba(static_cast<uint8_t>(i)));
		EXPECT_LT(filter_grid::log_one_minus_proba(static_cast<uint8_t>(i + 1)),
		          filter_grid::log_one_minus_proba(static_cast<uint8_t>(i)));
	}
}

} // namespace
