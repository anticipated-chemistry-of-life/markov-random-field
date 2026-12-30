//
// The diagnostics of one monitored quantity over one stretch of a chain.
//
// Recorded values in, numbers out. It knows nothing about the chain, stattools or ntfy.
//
#pragma once

#include <optional>
#include <span>

namespace diagnostics {

/// What a monitored quantity is. A field count has no move rate.
enum class TKind { scalar_parameter, field_count };

struct TSummary {
	double mean = 0.0;
	/// The sample standard deviation. One value has none.
	std::optional<double> sd;
	/// The fraction of the steps between neighbouring values at which the value changed.
	std::optional<double> move_rate;
};

/// `values` holds the stretch in chain order. It must not be empty.
[[nodiscard]] TSummary summarize(std::span<const double> values, TKind kind);

} // namespace diagnostics
