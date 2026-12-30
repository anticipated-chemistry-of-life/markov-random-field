#include "diagnostics/diagnostics.h"

#include <cmath>
#include <cstddef>

namespace diagnostics {

TSummary summarize(std::span<const double> values, TKind kind) {
	// Welford's update. A constant series keeps its value as mean and gets an sd of exactly 0.
	double mean           = 0.0;
	double sum_of_squares = 0.0;
	size_t n_moves        = 0;
	for (size_t i = 0; i < values.size(); ++i) {
		const double delta = values[i] - mean;
		mean += delta / static_cast<double>(i + 1);
		sum_of_squares += delta * (values[i] - mean);
		if (i > 0 && values[i] != values[i - 1]) { ++n_moves; }
	}

	TSummary summary{.mean = mean, .sd = {}, .move_rate = {}};
	if (values.size() < 2) { return summary; }

	const auto n_steps = static_cast<double>(values.size() - 1);
	summary.sd         = std::sqrt(sum_of_squares / n_steps);
	if (kind == TKind::scalar_parameter) {
		summary.move_rate = static_cast<double>(n_moves) / n_steps;
	}
	return summary;
}

} // namespace diagnostics
