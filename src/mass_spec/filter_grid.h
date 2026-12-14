#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

/// What a filter index means: the probability that a present molecule passes a filter.
///
/// A filter parameter is stored as one byte per (filter, molecule leaf). This module is the one
/// place that turns that byte into a probability, its log, and the log of its complement. Every
/// reader of a filter index goes through it; none divides by 255 or keeps its own table. It knows
/// nothing of the parameter, the DAG or the random generator.
///
/// The grid is the bin centres `(i + 0.5) / 255`, `i` in 0..254. It holds neither 0 nor 1, so
/// every log is finite. The grid is mirror symmetric, and index 127 is exactly 0.5.
namespace filter_grid {

/// The number of indices, 0..254.
inline constexpr std::size_t N_ENTRIES = 255;

namespace detail {
struct Tables {
	std::array<double, N_ENTRIES> p{};
	std::array<double, N_ENTRIES> log_p{};
	std::array<double, N_ENTRIES> log_one_minus_p{};

	Tables() {
		for (std::size_t i = 0; i < N_ENTRIES; ++i) {
			p[i]               = (static_cast<double>(i) + 0.5) / 255.0;
			log_p[i]           = std::log(p[i]);
			log_one_minus_p[i] = std::log1p(-p[i]);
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

/// `log p`.
[[nodiscard]] inline double log_proba(uint8_t index) { return detail::tables().log_p[index]; }

/// `log(1 - p)`.
[[nodiscard]] inline double log_one_minus_proba(uint8_t index) {
	return detail::tables().log_one_minus_p[index];
}

} // namespace filter_grid
