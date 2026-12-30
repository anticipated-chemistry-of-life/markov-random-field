#include "diagnostics/problems.h"

#include <fmt/format.h>

#include <array>

namespace diagnostics {

namespace {

struct TNamedQuantity {
	std::string_view name;
	std::string_view in_words;
	std::string_view in_table;
};

/// The quantities that are not shown under their own name.
constexpr std::array<TNamedQuantity, 4> named_quantities{{
    {"field_ones", "ones in field", "ones field"},
    {"leaf_pairs_bucket2", "both trees one", "both trees"},
    {"contamination_proba", "contamination", "contamin."},
    {"epsilon_simple_model", "epsilon_simple_model", "ε simple"},
}};

/// A quantity that each tree has one of. Its name is the tree name between `prefix` and `suffix`.
struct TTreeQuantity {
	std::string_view prefix;
	std::string_view suffix;
	/// Stands before the tree name in a table.
	std::string_view symbol;
};

constexpr std::array<TTreeQuantity, 3> tree_quantities{{
    {"gamma_", "", "γ"},
    {"", "_mean_log_nu", "μν"},
    {"", "_var_log_nu", "vν"},
}};

} // namespace

TDisplayName display_name(std::string_view name) {
	for (const auto &quantity : named_quantities) {
		if (name == quantity.name) {
			return {std::string(quantity.in_words), std::string(quantity.in_table)};
		}
	}
	for (const auto &[prefix, suffix, symbol] : tree_quantities) {
		if (name.size() > prefix.size() + suffix.size() && name.starts_with(prefix) &&
		    name.ends_with(suffix)) {
			const auto tree =
			    name.substr(prefix.size(), name.size() - prefix.size() - suffix.size());
			return {std::string(name), fmt::format("{} {}", symbol, tree)};
		}
	}
	return {std::string(name), std::string(name)};
}

std::vector<TProblem> describe_problems(const TReport &report) {
	std::string drifting;
	std::string stuck;
	std::string few_draws;
	const auto add = [](std::string &list, std::string_view entry) {
		if (!list.empty()) { list += ", "; }
		list += entry;
	};

	for (const auto &row : report.rows) {
		const std::string name = display_name(row.name).in_words;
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
