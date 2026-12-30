#pragma once

/// Turns run facts into a message for ntfy. It sends nothing (ntfy/TNtfyNotifier.h sends).
#include <cstddef>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace report {

struct TMessage {
	std::string title;
	std::string body;
	/// ntfy's priority, from 1 (min) to 5 (max).
	int priority = 3;
	std::vector<std::string> tags;
	/// Whether ntfy renders the body as Markdown. Markdown joins single line breaks.
	bool markdown = false;
	/// Names the notification within one run. A later message with the same name replaces it.
	/// Empty: ntfy gives the message a notification of its own.
	std::string sequence;
};

struct TTreeFacts {
	std::string name;
	size_t leaves = 0;
};

struct TMassSpecFacts {
	size_t runs     = 0;
	size_t features = 0;
	double tau      = 0.0;
	double rho      = 0.0;
};

/// What the start message reports.
struct TRunFacts {
	std::string name;
	std::vector<TTreeFacts> trees;
	std::vector<std::string> data_sources;
	/// Empty in a build without mass spec.
	std::optional<TMassSpecFacts> mass_spec;
	size_t iterations        = 0;
	size_t burnin_rounds     = 0;
	size_t burnin_iterations = 0;
	size_t threads           = 0;
	long seed                = 0;
	std::string commit;
};

/// The title of every message: the run name, then what the message reports.
[[nodiscard]] std::string title(std::string_view run_name, std::string_view phase);

[[nodiscard]] TMessage started(const TRunFacts &run);

} // namespace report
