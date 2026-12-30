#include "diagnostics/diagnostics.h"

#include "coretools/Distributions/TNormalDistr.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <utility>
#include <vector>

namespace diagnostics {

namespace {

/// Mean and sum of squared deviations, by Welford's update. A constant series keeps its value as
/// mean and gets a sum of exactly 0.
struct TMoments {
	double mean           = 0.0;
	double sum_of_squares = 0.0;
};

TMoments moments(std::span<const double> values) {
	TMoments result;
	for (size_t i = 0; i < values.size(); ++i) {
		const double delta = values[i] - result.mean;
		result.mean += delta / static_cast<double>(i + 1);
		result.sum_of_squares += delta * (values[i] - result.mean);
	}
	return result;
}

/// The normal scores of the ranks of both halves together. Tied values share their average rank.
/// An odd stretch loses its middle value.
std::vector<double> normal_scores_of_halves(std::span<const double> values) {
	const size_t half = values.size() / 2;
	const size_t n    = 2 * half;
	std::vector<std::pair<double, size_t>> sorted;
	sorted.reserve(n);
	for (size_t i = 0; i < half; ++i) {
		sorted.emplace_back(values[i], i);
		sorted.emplace_back(values[values.size() - half + i], half + i);
	}
	std::sort(sorted.begin(), sorted.end());

	std::vector<double> scores(n);
	for (size_t first = 0; first < n;) {
		size_t end = first + 1;
		while (end < n && sorted[end].first == sorted[first].first) { ++end; }
		// The ranks are first + 1 to end.
		const double rank  = 0.5 * static_cast<double>(first + 1 + end);
		// Blom's offsets, as in Vehtari et al. (2021).
		const double p     = (rank - 0.375) / (static_cast<double>(n) + 0.25);
		const double score = coretools::probdist::TNormalDistr::invCumulativeDensity(p, 0.0, 1.0);
		for (; first < end; ++first) { scores[sorted[first].second] = score; }
	}
	return scores;
}

std::vector<double> block_means(std::span<const double> values) {
	const size_t n_blocks = std::min(trend_points, values.size());
	std::vector<double> means;
	means.reserve(n_blocks);
	for (size_t i = 0; i < n_blocks; ++i) {
		const size_t first = i * values.size() / n_blocks;
		const size_t end   = (i + 1) * values.size() / n_blocks;
		means.push_back(moments(values.subspan(first, end - first)).mean);
	}
	return means;
}

std::optional<double> split_rhat(std::span<const double> values) {
	const std::vector<double> scores = normal_scores_of_halves(values);
	const size_t half                = scores.size() / 2;
	const TMoments first             = moments(std::span(scores).first(half));
	const TMoments second            = moments(std::span(scores).last(half));

	const auto length       = static_cast<double>(half);
	const double within     = 0.5 * (first.sum_of_squares + second.sum_of_squares) / (length - 1.0);
	// The variance of the two means.
	const double difference = first.mean - second.mean;
	const double between    = 0.5 * difference * difference;

	if (within > 0.0) { return std::sqrt((length - 1.0) / length + between / within); }
	if (between > 0.0) { return std::numeric_limits<double>::infinity(); }
	return std::nullopt;
}

/// The discrete Fourier transform, in place. The size must be a power of two. The stage that
/// joins blocks of `half` values reads its roots of unity from `roots[half]` on.
void fourier_transform(std::vector<std::complex<double>> &x,
                       const std::vector<std::complex<double>> &roots) {
	const size_t n = x.size();
	for (size_t i = 1, j = 0; i < n; ++i) {
		size_t bit = n >> 1;
		for (; j & bit; bit >>= 1) { j ^= bit; }
		j ^= bit;
		if (i < j) { std::swap(x[i], x[j]); }
	}
	for (size_t half = 1; half < n; half <<= 1) {
		for (size_t start = 0; start < n; start += 2 * half) {
			for (size_t k = 0; k < half; ++k) {
				std::complex<double> &even       = x[start + k];
				std::complex<double> &odd        = x[start + half + k];
				const std::complex<double> &root = roots[half + k];
				// The product by hand: operator* also checks for infinities, which is slow here.
				const double real = odd.real() * root.real() - odd.imag() * root.imag();
				const double imag = odd.real() * root.imag() + odd.imag() * root.real();
				odd               = {even.real() - real, even.imag() - imag};
				even              = {even.real() + real, even.imag() + imag};
			}
		}
	}
}

/// The autocovariances of all lags, up to one common factor. The Fourier transform costs
/// n log n, where the direct sum over a slowly decaying series costs n squared.
std::vector<std::complex<double>> autocovariances(std::span<const double> values, double mean) {
	// At least twice the length, so that the circular correlation is the linear one.
	const size_t size = std::bit_ceil(2 * values.size());
	std::vector<std::complex<double>> roots(size);
	for (size_t k = 0; k < size / 2; ++k) {
		roots[size / 2 + k] = std::polar(1.0, -2.0 * std::numbers::pi * static_cast<double>(k) /
		                                          static_cast<double>(size));
	}
	// A shorter stage takes every second root of the next longer one.
	for (size_t i = size / 2 - 1; i > 0; --i) { roots[i] = roots[2 * i]; }

	std::vector<std::complex<double>> x(size);
	for (size_t i = 0; i < values.size(); ++i) { x[i] = values[i] - mean; }
	fourier_transform(x, roots);
	for (auto &value : x) { value = std::norm(value); }
	// The power spectrum is real and even, so a second forward transform inverts it.
	fourier_transform(x, roots);
	return x;
}

/// `values` must vary and hold at least three of them.
std::optional<double> effective_sample_size(std::span<const double> values, double mean) {
	const auto acov      = autocovariances(values, mean);
	const size_t n_pairs = (values.size() - 1) / 2;

	// Geyer: add the pairs of neighbouring lags while they are positive, and do not let a pair
	// exceed the one before it.
	double smallest = std::numeric_limits<double>::infinity();
	double sum      = 0.0;
	for (size_t m = 0; m < n_pairs; ++m) {
		const double pair = (acov[2 * m].real() + acov[2 * m + 1].real()) / acov[0].real();
		if (pair <= 0.0) { break; }
		smallest = std::min(smallest, pair);
		sum += smallest;
	}

	// A strongly alternating series can give a time of 0 or less. It has no size then.
	const double autocorrelation_time = 2.0 * sum - 1.0;
	if (autocorrelation_time <= 0.0) { return std::nullopt; }
	return static_cast<double>(values.size()) / autocorrelation_time;
}

} // namespace

TSummary summarize(std::span<const double> values, TKind kind, TPhase phase) {
	const TMoments all = moments(values);
	size_t n_moves     = 0;
	for (size_t i = 1; i < values.size(); ++i) {
		if (values[i] != values[i - 1]) { ++n_moves; }
	}

	TSummary summary;
	summary.mean = all.mean;
	if (values.size() < 2) { return summary; }

	const auto n_steps = static_cast<double>(values.size() - 1);
	summary.sd         = std::sqrt(all.sum_of_squares / n_steps);
	summary.trend      = block_means(values);
	if (kind == TKind::scalar_parameter) {
		summary.move_rate     = static_cast<double>(n_moves) / n_steps;
		summary.barely_moving = *summary.move_rate < min_move_rate;
	}

	if (summary.barely_moving || values.size() < 4 || n_moves == 0) { return summary; }
	summary.split_rhat            = split_rhat(values);
	summary.effective_sample_size = effective_sample_size(values, all.mean);
	summary.still_drifting        = summary.split_rhat && *summary.split_rhat > max_split_rhat;
	summary.too_few_draws         = phase == TPhase::sampling && summary.effective_sample_size &&
	                                *summary.effective_sample_size < min_effective_sample_size;
	return summary;
}

} // namespace diagnostics
