#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <utility>

#include "coretools/Main/TError.h"
#include "coretools/Math/mathFunctions.h"
#include "coretools/Strings/convertString.h"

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

/// Reads the parameters 'a,b' of a Beta prior on the filter probability. Both must be finite and
/// strictly positive; otherwise it throws a user error naming `--filter_proba_prior_parameters`.
[[nodiscard]] inline std::pair<double, double> parse_beta_parameters(std::string_view text) {
	double a = 0.0;
	double b = 0.0;
	coretools::str::convertString(
	    text, "--filter_proba_prior_parameters are the parameters 'a,b' of a Beta prior. ", a, b);
	if (!std::isfinite(a) || !std::isfinite(b) || a <= 0.0 || b <= 0.0) {
		throw coretools::TUserError("--filter_proba_prior_parameters must be finite and strictly "
		                            "positive, but got a = ",
		                            a, " and b = ", b, ".");
	}
	return {a, b};
}

/// The Beta(a, b) mass of every bin of the grid: bin `i` is `(i/255, (i+1)/255]` and carries
/// `I_{(i+1)/255}(a,b) - I_{i/255}(a,b)`, `I` the regularized incomplete Beta function. The upper
/// bins use `I_x(a,b) = 1 - I_{1-x}(b,a)`, i.e. the mass is `I_{1-i/255}(b,a) -
/// I_{1-(i+1)/255}(b,a)`, so that no difference of two numbers near 1 loses the mass of a tail bin.
/// The masses sum to 1 up to the accuracy of the incomplete Beta function (about 1e-8). `a` and
/// `b` must be finite and strictly positive, else this throws a user error.
[[nodiscard]] inline std::array<double, N_ENTRIES> beta_bin_masses(double a, double b) {
	if (!std::isfinite(a) || !std::isfinite(b) || a <= 0.0 || b <= 0.0) {
		throw coretools::TUserError("--filter_proba_prior_parameters must be finite and strictly "
		                            "positive, but got a = ",
		                            a, " and b = ", b, ".");
	}
	using coretools::TIncompleteBeta::incompleteBeta;
	const coretools::StrictlyPositive sa(a);
	const coretools::StrictlyPositive sb(b);
	const auto n = static_cast<double>(N_ENTRIES);

	std::array<double, N_ENTRIES> masses{};
	for (std::size_t i = 0; i < N_ENTRIES; ++i) {
		const double lo = static_cast<double>(i) / n;
		const double hi = static_cast<double>(i + 1) / n;
		double mass     = 0.0;
		if (hi <= 0.5) {
			mass = incompleteBeta(sa, sb, coretools::Probability(hi)) -
			       incompleteBeta(sa, sb, coretools::Probability(lo));
		} else {
			mass = incompleteBeta(sb, sa, coretools::Probability(1.0 - lo)) -
			       incompleteBeta(sb, sa, coretools::Probability(1.0 - hi));
		}
		masses[i] = std::max(mass, 0.0);
	}
	return masses;
}

/// `log` of `beta_bin_masses(a, b)`. A bin whose mass underflows to 0 has log `-inf`.
[[nodiscard]] inline std::array<double, N_ENTRIES> beta_log_bin_masses(double a, double b) {
	auto masses = beta_bin_masses(a, b);
	for (auto &m : masses) { m = std::log(m); }
	return masses;
}

/// The probability a filter index stands for.
[[nodiscard]] inline double proba(uint8_t index) { return detail::tables().p[index]; }

/// `log p`.
[[nodiscard]] inline double log_proba(uint8_t index) { return detail::tables().log_p[index]; }

/// `log(1 - p)`.
[[nodiscard]] inline double log_one_minus_proba(uint8_t index) {
	return detail::tables().log_one_minus_p[index];
}

} // namespace filter_grid
