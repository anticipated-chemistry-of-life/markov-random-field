#include "report.h"

#include "diagnostics/problems.h"

#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <sstream>

namespace report {

namespace {

/// ntfy turns a longer message into an attachment.
constexpr size_t max_body_bytes   = 4095;
/// A longer run name loses its middle, so that the launch name at its end stays.
constexpr size_t max_name_width   = 80;
/// The first column of both tables.
constexpr size_t label_width      = 12;
/// What a table shows for a value that was not computed.
constexpr std::string_view absent = "–";

// Widths count displayed characters: code points, without the combining marks U+0300 to U+036F.

bool starts_column(std::string_view text, size_t i) {
	const auto byte = static_cast<unsigned char>(text[i]);
	if ((byte & 0xC0) == 0x80) { return false; }
	if (byte == 0xCC) { return false; }
	return !(byte == 0xCD && i + 1 < text.size() &&
	         static_cast<unsigned char>(text[i + 1]) <= 0xAF);
}

size_t display_width(std::string_view text) {
	size_t width = 0;
	for (size_t i = 0; i < text.size(); ++i) { width += starts_column(text, i) ? 1 : 0; }
	return width;
}

/// The first `width` columns of `text`.
std::string_view head(std::string_view text, size_t width) {
	size_t seen = 0;
	for (size_t i = 0; i < text.size(); ++i) {
		if (starts_column(text, i) && ++seen > width) { return text.substr(0, i); }
	}
	return text;
}

/// The end of `text`, at most `bytes` long, from a character boundary on.
std::string_view tail_bytes(std::string_view text, size_t bytes) {
	size_t first = text.size() - std::min(bytes, text.size());
	while (first < text.size() && !starts_column(text, first)) { ++first; }
	return text.substr(first);
}

std::string pad_right(std::string_view text, size_t width) {
	std::string result(text);
	result.append(width - std::min(width, display_width(text)), ' ');
	return result;
}

std::string pad_left(std::string_view text, size_t width) {
	std::string result(width - std::min(width, display_width(text)), ' ');
	result += text;
	return result;
}

/// Three digits or so, in at most 8 columns below 10^12.
std::string format_number(double value) {
	const double size = std::abs(value);
	if (std::isinf(value)) { return value > 0 ? "inf" : "-inf"; }
	if (size == 0.0) { return "0"; }
	for (const auto &[unit, suffix] : {std::pair{1e9, "G"}, {1e6, "M"}, {1e4, "k"}}) {
		if (size < unit) { continue; }
		const double scaled = value / (suffix[0] == 'k' ? 1e3 : unit);
		const int decimals  = std::abs(scaled) < 10 ? 2 : (std::abs(scaled) < 100 ? 1 : 0);
		return fmt::format("{:.{}f}{}", scaled, decimals, suffix);
	}
	if (size >= 100) { return fmt::format("{:.0f}", value); }
	if (size >= 10) { return fmt::format("{:.1f}", value); }
	if (size >= 1) { return fmt::format("{:.2f}", value); }
	if (size >= 0.1) { return fmt::format("{:.3f}", value); }
	if (size >= 0.001) { return fmt::format("{:.3g}", value); }
	return fmt::format("{:.1e}", value);
}

std::string format_rhat(std::optional<double> rhat) {
	if (!rhat) { return std::string(absent); }
	if (std::isinf(*rhat)) { return "inf"; }
	if (*rhat < 10) { return fmt::format("{:.2f}", *rhat); }
	if (*rhat < 100) { return fmt::format("{:.1f}", *rhat); }
	return *rhat < 1000 ? fmt::format("{:.0f}", *rhat) : ">999";
}

std::string format_sample_size(std::optional<double> size) {
	if (!size) { return std::string(absent); }
	return *size < 1e4 ? fmt::format("{:.0f}", *size) : format_number(*size);
}

std::string format_move_rate(std::optional<double> rate) {
	if (!rate) { return std::string(absent); }
	const double percent = 100.0 * *rate;
	return percent < 10 ? fmt::format("{:.1f}%", percent) : fmt::format("{:.0f}%", percent);
}

std::string format_duration(double seconds) {
	const auto total = static_cast<long long>(std::llround(seconds));
	if (total < 60) { return fmt::format("{} s", total); }
	if (total < 3600) { return fmt::format("{} min {} s", total / 60, total % 60); }
	if (total < 86400) { return fmt::format("{} h {} min", total / 3600, total % 3600 / 60); }
	return fmt::format("{} d {} h", total / 86400, total % 86400 / 3600);
}

std::string format_speed(double seconds) {
	if (seconds >= 1) { return fmt::format("{:.2f} s", seconds); }
	if (seconds >= 1e-3) { return fmt::format("{:.3g} ms", 1e3 * seconds); }
	return fmt::format("{:.3g} µs", 1e6 * seconds);
}

/// The shape of the movement, scaled from the lowest block mean to the highest.
std::string sparkline(const std::vector<double> &trend) {
	static constexpr std::array<std::string_view, diagnostics::trend_points> levels{
	    "▁", "▂", "▃", "▄", "▅", "▆", "▇", "█"};
	if (trend.empty()) { return std::string(absent); }
	const auto [lowest, highest] = std::minmax_element(trend.begin(), trend.end());
	const double range           = *highest - *lowest;
	std::string result;
	for (const double value : trend) {
		const double position = range > 0 ? (value - *lowest) / range : 0.0;
		result += levels[static_cast<size_t>(std::lround(position * (levels.size() - 1)))];
	}
	return result;
}

/// The name of a monitored quantity in the first column of a table.
std::string label(std::string_view name) {
	const auto with_tree = [name](std::string_view prefix,
	                              std::string_view suffix) -> std::optional<std::string_view> {
		if (name.size() <= prefix.size() + suffix.size() || !name.starts_with(prefix) ||
		    !name.ends_with(suffix)) {
			return std::nullopt;
		}
		return name.substr(prefix.size(), name.size() - prefix.size() - suffix.size());
	};

	std::string result(name);
	if (name == "field_ones") {
		result = "ones field";
	} else if (name == "leaf_pairs_bucket2") {
		result = "both trees";
	} else if (name == "epsilon_simple_model") {
		result = "ε simple";
	} else if (name == "contamination_proba") {
		result = "contamin.";
	} else if (const auto tree = with_tree("gamma_", "")) {
		result = fmt::format("γ {}", *tree);
	} else if (const auto tree = with_tree("", "_mean_log_nu")) {
		result = fmt::format("μν {}", *tree);
	} else if (const auto tree = with_tree("", "_var_log_nu")) {
		result = fmt::format("vν {}", *tree);
	}
	if (display_width(result) > label_width) {
		result = std::string(head(result, label_width - 1)) + "…";
	}
	return pad_right(result, label_width) + " ";
}

/// A line of a table, without the spaces at its end.
void add_line(std::string &table, std::string line) {
	line.erase(line.find_last_not_of(' ') + 1);
	table += line;
	table += '\n';
}

std::string diagnostics_table(const diagnostics::TReport &report) {
	std::string table = "```\n";
	add_line(table, pad_right("", label_width + 1) + pad_right("trend", diagnostics::trend_points) +
	                    pad_left("R̂", 5) + pad_left("ESS", 6) + pad_left("move", 6));
	for (const auto &row : report.rows) {
		const diagnostics::TSummary &summary = row.summary;
		if (row.held) {
			add_line(table, label(row.name) + "held");
			continue;
		}
		// A field count has no move rate at all. A parameter may not have one yet.
		const bool is_count = row.kind == diagnostics::TKind::field_count;
		add_line(table, label(row.name) +
		                    pad_right(sparkline(summary.trend), diagnostics::trend_points) +
		                    pad_left(format_rhat(summary.split_rhat), 5) +
		                    pad_left(format_sample_size(summary.effective_sample_size), 6) +
		                    pad_left(is_count ? "" : format_move_rate(summary.move_rate), 6));
	}
	return table + "```";
}

std::string values_table(const diagnostics::TReport &report) {
	std::string table = "```\n";
	add_line(table, pad_right("", label_width + 1) + pad_right("mean", 9) + "sd");
	for (const auto &row : report.rows) {
		add_line(table,
		         label(row.name) + pad_right(format_number(row.summary.mean), 9) +
		             (row.summary.sd ? format_number(*row.summary.sd) : std::string(absent)));
	}
	return table + "```";
}

/// What every report shares: the problems, `status`, then the two tables.
TMessage report_message(std::string_view run_name, std::string_view phase,
                        const diagnostics::TReport &report, std::string_view status) {
	const auto problems = diagnostics::describe_problems(report);

	TMessage message;
	message.title    = title(run_name, phase);
	message.markdown = true;
	// Markdown joins single line breaks, so each part is a paragraph of its own.
	for (const auto &problem : problems) {
		message.body += fmt::format("**{}:** {}\n\n", problem.name, problem.quantities);
	}
	if (report.rows.empty()) {
		message.body += "No monitored quantity was recorded\n\n";
	} else if (problems.empty()) {
		message.body += fmt::format("{}\n\n", diagnostics::no_problem_sentence);
	}
	message.body += status;
	if (!report.rows.empty()) {
		message.body += "\n\n" + diagnostics_table(report) + "\n\n" + values_table(report);
	}
	if (!problems.empty()) { message.tags = {"warning"}; }
	return message;
}

/// The priority, the tag and the sequence of a message with a notification of its own.
void stand_alone(TMessage &message, std::string clean_tag, std::string sequence) {
	const bool is_flagged = !message.tags.empty();
	message.priority      = is_flagged ? 4 : 3;
	if (!is_flagged) { message.tags = {std::move(clean_tag)}; }
	message.sequence = std::move(sequence);
}

std::string time_left(const diagnostics::TReport &report, const TChainLength &chain,
                      double seconds_per_iteration) {
	size_t left = 0;
	if (report.phase == diagnostics::TPhase::burnin) {
		left = (chain.burnin_rounds - report.burnin_round) * chain.burnin_iterations +
		       chain.sampling_iterations;
	} else {
		left = chain.sampling_iterations - report.iterations;
	}
	return fmt::format("**About {} left** · {} per iteration",
	                   format_duration(static_cast<double>(left) * seconds_per_iteration),
	                   format_speed(seconds_per_iteration));
}

} // namespace

TMessage routine(std::string_view run_name, const diagnostics::TReport &report,
                 const TChainLength &chain, double seconds_per_iteration) {
	const std::string phase =
	    report.phase == diagnostics::TPhase::burnin
	        ? fmt::format("burn-in {}/{}", report.burnin_round, chain.burnin_rounds)
	        : fmt::format("sampling {}/10", 10 * report.iterations / chain.sampling_iterations);
	TMessage message =
	    report_message(run_name, phase, report, time_left(report, chain, seconds_per_iteration));
	message.priority = 2;
	if (message.tags.empty()) { message.tags = {"hourglass_flowing_sand"}; }
	message.sequence = "progress";
	return message;
}

TMessage burnin_finished(std::string_view run_name, const diagnostics::TReport &report,
                         const TChainLength &chain, double seconds_per_iteration) {
	TMessage message = report_message(run_name, "burn-in finished", report,
	                                  time_left(report, chain, seconds_per_iteration));
	stand_alone(message, "white_check_mark", "burnin-finished");
	return message;
}

TMessage finished(std::string_view run_name, const diagnostics::TReport &report,
                  double total_seconds, std::string_view output_directory) {
	TMessage message =
	    report_message(run_name, "finished", report,
		               fmt::format("**Finished in {}**", format_duration(total_seconds)));
	stand_alone(message, "tada", "finished");

	// A very long path loses its start, so that the message stays a message.
	constexpr std::string_view before = "\n\nOutput: `";
	constexpr std::string_view cut    = "…";
	const size_t used                 = message.body.size() + before.size() + 1;
	const size_t room                 = max_body_bytes - std::min(max_body_bytes, used);
	message.body += before;
	if (output_directory.size() <= room) {
		message.body += output_directory;
	} else {
		message.body += cut;
		message.body += tail_bytes(output_directory, room - std::min(room, cut.size()));
	}
	message.body += '`';
	return message;
}

TMessage went_silent(std::string_view run_name, std::chrono::duration<double> report_interval) {
	// The delays that ntfy accepts.
	constexpr std::chrono::duration<double> shortest = std::chrono::seconds(10);
	constexpr std::chrono::duration<double> longest  = std::chrono::days(3);

	TMessage message;
	message.title = title(run_name, "went silent");
	message.delay = std::chrono::ceil<std::chrono::seconds>(
	    std::clamp(3.0 * report_interval, shortest, longest));
	message.body     = fmt::format("No report for {}. The machine may be down or offline.",
	                               format_duration(static_cast<double>(message.delay.count())));
	message.priority = 4;
	message.tags     = {"mute"};
	message.sequence = silent_sequence;
	return message;
}

TMessage went_silent_after_burnin(std::string_view run_name,
                                  std::chrono::duration<double> latest_interval,
                                  double seconds_per_iteration, const TChainLength &chain) {
	// The first sampling report comes after this many iterations (TRecorder::record).
	const size_t tenth = (chain.sampling_iterations + 9) / 10;
	const std::chrono::duration<double> expected(seconds_per_iteration *
	                                             static_cast<double>(tenth));
	return went_silent(run_name, std::max(latest_interval, expected));
}

std::string title(std::string_view run_name, std::string_view phase) {
	std::string result(run_name);
	const size_t width = display_width(run_name);
	if (width > max_name_width) {
		const size_t kept  = max_name_width - 1;
		const size_t front = kept / 2;
		const std::string_view rest =
		    run_name.substr(head(run_name, width - (kept - front)).size());
		result = std::string(head(run_name, front)) + "…" + std::string(rest);
	}
	result += " · ";
	result += phase;
	return result;
}

TMessage started(const TRunFacts &run) {
	std::ostringstream body;
	for (const auto &tree : run.trees) {
		body << "- " << tree.name << ": " << tree.leaves << " leaves\n";
	}
	body << "- data: ";
	for (size_t i = 0; i < run.data_sources.size(); ++i) {
		body << (i > 0 ? ", " : "") << run.data_sources[i];
	}
	body << "\n";
	if (run.mass_spec) {
		body << "- mass spec: " << run.mass_spec->runs << " runs, " << run.mass_spec->features
		     << " features, τ = " << run.mass_spec->tau << ", ρ = " << run.mass_spec->rho << "\n";
	}
	body << "- " << run.iterations << " iterations";
	if (run.burnin_rounds == 0) {
		body << ", no burn-in\n";
	} else {
		body << " after " << run.burnin_rounds << " burn-in rounds of " << run.burnin_iterations
		     << "\n";
	}
	body << "- " << run.threads << " threads, seed " << run.seed << "\n";
	body << "- commit " << run.commit;

	TMessage message;
	message.title    = title(run.name, "started");
	message.body     = body.str();
	message.tags     = {"rocket"};
	message.markdown = true;
	message.sequence = "started";
	return message;
}

} // namespace report
