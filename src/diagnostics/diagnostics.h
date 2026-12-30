//
// The diagnostics of one monitored quantity over one stretch of a chain.
//
// Recorded values in, numbers and flags out. It knows nothing about the chain, stattools or ntfy.
//
#pragma once

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace diagnostics {

/// What a monitored quantity is. A field count has no move rate.
enum class TKind { scalar_parameter, field_count };

enum class TPhase { burnin, sampling };

/// A move rate below this flags the quantity as barely moving.
inline constexpr double min_move_rate             = 0.05;
/// A split R-hat above this flags the quantity as still drifting.
inline constexpr double max_split_rhat            = 1.05;
/// An effective sample size below this flags a sampling stretch as too few draws.
inline constexpr double min_effective_sample_size = 100.0;
/// The number of points of a trend.
inline constexpr size_t trend_points              = 8;

struct TSummary {
	double mean = 0.0;
	/// The sample standard deviation. One value has none.
	std::optional<double> sd;
	/// Rank-normalised split R-hat. It is infinite if the halves differ and neither half varies.
	std::optional<double> split_rhat;
	/// Geyer's initial monotone sequence, as `model_validation/src/mixing/traces.py` computes it.
	std::optional<double> effective_sample_size;
	/// The fraction of the steps between neighbouring values at which the value changed.
	std::optional<double> move_rate;
	/// The means of consecutive blocks of the stretch, in chain order: `trend_points` of them, or
	/// one per value of a shorter stretch. One value has no trend.
	std::vector<double> trend;

	// The flags. A barely moving quantity has neither split R-hat nor effective sample size.
	bool barely_moving  = false;
	bool still_drifting = false;
	bool too_few_draws  = false;
};

/// `values` holds the stretch in chain order. It must not be empty. A stretch of fewer than four
/// values, or a constant one, has neither split R-hat nor effective sample size.
[[nodiscard]] TSummary summarize(std::span<const double> values, TKind kind, TPhase phase);

} // namespace diagnostics
