#include "diagnostics/problems.h"

#include <fmt/format.h>

namespace diagnostics {

namespace {

/// The name of a monitored quantity in a sentence.
std::string_view in_words(std::string_view name) {
	if (name == "field_ones") { return "ones in field"; }
	if (name == "leaf_pairs_bucket2") { return "both trees one"; }
	if (name == "contamination_proba") { return "contamination"; }
	return name;
}

} // namespace

std::vector<TProblem> describe_problems(const TReport &report) {
	std::string drifting;
	std::string stuck;
	std::string few_draws;
	const auto add = [](std::string &list, std::string_view entry) {
		if (!list.empty()) { list += ", "; }
		list += entry;
	};

	for (const auto &row : report.rows) {
		const std::string_view name = in_words(row.name);
		if (row.summary.still_drifting) { add(drifting, name); }
		if (row.summary.barely_moving) {
			add(stuck, fmt::format("{} ({:.1f}%)", name, 100.0 * *row.summary.move_rate));
		}
		if (row.summary.too_few_draws) { add(few_draws, name); }
	}

	std::vector<TProblem> problems;
	if (!drifting.empty()) { problems.push_back({"Still drifting", std::move(drifting)}); }
	if (!stuck.empty()) { problems.push_back({"Barely moving", std::move(stuck)}); }
	if (!few_draws.empty()) { problems.push_back({"Too few draws", std::move(few_draws)}); }
	return problems;
}

} // namespace diagnostics
