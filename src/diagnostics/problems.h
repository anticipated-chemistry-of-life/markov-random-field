//
// The problems of a report, in words. The log and the notifications share them.
//
// The wording never claims convergence. One chain can only show that it has not converged.
//
#pragma once

#include "diagnostics/TRecorder.h"
#include <string>
#include <string_view>
#include <vector>

namespace diagnostics {

/// What a report without a problem says.
inline constexpr std::string_view no_problem_sentence =
    "No sign of non-convergence in the monitored quantities";

/// The two forms in which a monitored quantity is shown.
struct TDisplayName {
	/// In a sentence that names a problem.
	std::string in_words;
	/// In the first column of a table.
	std::string in_table;
};

/// A quantity without a form of its own is shown under its own name.
[[nodiscard]] TDisplayName display_name(std::string_view name);

struct TProblem {
	/// The flag in words, for example "Still drifting".
	std::string_view name;
	/// The quantities that carry it, separated by commas.
	std::string quantities;
};

/// One entry per flag that a quantity of the report carries. Empty if none does.
[[nodiscard]] std::vector<TProblem> describe_problems(const TReport &report);

} // namespace diagnostics
