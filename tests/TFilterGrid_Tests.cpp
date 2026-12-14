#include "mass_spec/filter_grid.h"
#include "gtest/gtest.h"
#include <cmath>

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

} // namespace
