#pragma once

/// Turns run facts and diagnostics into a message for ntfy. It sends nothing
/// (ntfy/TNtfyNotifier.h sends).
#include "diagnostics/TRecorder.h"
#include <chrono>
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
	/// How long ntfy holds the message before it delivers it. Zero: it delivers at once.
	std::chrono::seconds delay{0};
};

/// The sequence name of the "went silent" alert. `launch` uses it too
/// (scope_preparation/launch.py).
inline constexpr std::string_view silent_sequence = "silent";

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

/// The length of the chain, which says how much of it is left.
struct TChainLength {
	size_t burnin_rounds       = 0;
	size_t burnin_iterations   = 0;
	size_t sampling_iterations = 0;
};

/// The title of every message: the run name, then what the message reports. A very long run name
/// loses its middle.
[[nodiscard]] std::string title(std::string_view run_name, std::string_view phase);

[[nodiscard]] TMessage started(const TRunFacts &run);

// Every body below is Markdown, names the problems first and stays under ntfy's 4,096 bytes.
// `seconds_per_iteration` is the speed of the latest burn-in round or tenth of sampling.

/// The report of a burn-in round, or of a tenth of sampling. Each one replaces the one before it.
[[nodiscard]] TMessage routine(std::string_view run_name, const diagnostics::TReport &report,
                               const TChainLength &chain, double seconds_per_iteration);

/// The report of the last burn-in round, in place of that round's routine report.
[[nodiscard]] TMessage burnin_finished(std::string_view run_name,
                                       const diagnostics::TReport &report,
                                       const TChainLength &chain, double seconds_per_iteration);

/// The report of every sampling iteration, for when the outputs are written.
[[nodiscard]] TMessage finished(std::string_view run_name, const diagnostics::TReport &report,
                                double total_seconds, std::string_view output_directory);

/// The alert for a run that goes silent. ntfy delivers it after three times `report_interval`,
/// within its limits of 10 seconds and 3 days. A later one replaces it.
[[nodiscard]] TMessage went_silent(std::string_view run_name,
                                   std::chrono::duration<double> report_interval);

/// The same alert after the last burn-in round. The next report is a tenth of sampling, which
/// can take much longer than a burn-in round. So the alert waits for the longer of the two.
[[nodiscard]] TMessage went_silent_after_burnin(std::string_view run_name,
                                                std::chrono::duration<double> latest_interval,
                                                double seconds_per_iteration,
                                                const TChainLength &chain);

} // namespace report
