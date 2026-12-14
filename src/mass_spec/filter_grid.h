#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>

/// What a filter index means: the probability that a present molecule passes a filter.
///
/// A filter parameter is stored as one byte per (filter, molecule leaf). This module is the one
/// place that turns that byte into a probability, its log, and the log of its complement. Every
/// reader of a filter index goes through it; none divides by 255 or keeps its own table. It knows
/// nothing of the parameter, the DAG or the random generator.
///
/// The grid is `i / 255`. A probability of 0 or 1 has no finite log: the log of the impossible
/// event is `lowest()`, finite, so a ratio that sums it stays a number.
namespace filter_grid {

/// One more than the largest byte, the table size.
inline constexpr std::size_t N_ENTRIES = 256;

namespace detail {
/// `x` rounded to nine significant digits (`%.8e`). The logs were once a hard-coded table of that
/// precision. A likelihood ratio differing in its ninth digit can flip a Metropolis decision, so
/// the logs keep that precision: a fixed-seed run still reproduces the traces made with the table.
[[nodiscard]] inline double nine_digits(double x) {
	char text[32];
	std::snprintf(text, sizeof text, "%.8e", x);
	return std::strtod(text, nullptr);
}

struct Tables {
	std::array<double, N_ENTRIES> p{};
	std::array<double, N_ENTRIES> log_p{};
	std::array<double, N_ENTRIES> log_one_minus_p{};

	Tables() {
		constexpr double impossible = std::numeric_limits<double>::lowest();
		for (std::size_t i = 0; i < N_ENTRIES; ++i) {
			p[i]               = static_cast<double>(i) / 255.0;
			log_p[i]           = i == 0 ? impossible : nine_digits(std::log(p[i]));
			log_one_minus_p[i] = i == N_ENTRIES - 1 ? impossible : nine_digits(std::log1p(-p[i]));
		}
	}
};

[[nodiscard]] inline const Tables &tables() {
	static const Tables t;
	return t;
}
} // namespace detail

/// The probability a filter index stands for.
[[nodiscard]] inline double proba(uint8_t index) { return detail::tables().p[index]; }

/// `log p`; `lowest()` where p = 0.
[[nodiscard]] inline double log_proba(uint8_t index) { return detail::tables().log_p[index]; }

/// `log(1 - p)`; `lowest()` where p = 1.
[[nodiscard]] inline double log_one_minus_proba(uint8_t index) {
	return detail::tables().log_one_minus_p[index];
}

} // namespace filter_grid
