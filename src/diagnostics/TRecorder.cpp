#include "diagnostics/TRecorder.h"

#include "coretools/Main/TLog.h"
#include "diagnostics/problems.h"

#include <fmt/format.h>

#include <optional>

namespace diagnostics {

namespace {

/// The shortest text that reads back as the same number.
std::string format_value(std::optional<double> value) {
	return value ? fmt::format("{}", *value) : "NA";
}

/// Four digits are enough to read in the log.
std::string round_value(std::optional<double> value) {
	return value ? fmt::format("{:.4g}", *value) : "NA";
}

/// The flags column of a row. A held quantity cannot be flagged, because it is constant.
std::string format_flags(const TReport::TRow &row) {
	if (row.held) { return "held"; }
	std::string flags;
	const auto add = [&flags](bool is_set, std::string_view flag) {
		if (!is_set) { return; }
		if (!flags.empty()) { flags += ','; }
		flags += flag;
	};
	add(row.summary.still_drifting, "still_drifting");
	add(row.summary.barely_moving, "barely_moving");
	add(row.summary.too_few_draws, "too_few_draws");
	return flags.empty() ? "none" : flags;
}

} // namespace

void TRecorder::monitor(std::string name, TKind kind, std::function<double()> read, bool held) {
	_quantities.push_back({std::move(name), kind, std::move(read), held, {}});
}

void TRecorder::_start_stretch() {
	for (auto &quantity : _quantities) { quantity.values.clear(); }
	_length = 0;
}

const TReport *TRecorder::record() {
	for (auto &quantity : _quantities) { quantity.values.push_back(quantity.read()); }
	++_length;

	if (_phase == TPhase::burnin || _length >= _n_sampling_iterations) { return nullptr; }
	// True when this iteration completes another tenth of the chain.
	const bool is_due =
	    10 * _length / _n_sampling_iterations > 10 * (_length - 1) / _n_sampling_iterations;
	return is_due ? &_make_report() : nullptr;
}

const TReport *TRecorder::end_burnin_round() {
	++_round;
	if (_length == 0) { return nullptr; }
	const TReport &report = _make_report();
	_start_stretch();
	return &report;
}

const TReport *TRecorder::end_burnin(size_t n_sampling_iterations) {
	_phase                 = TPhase::sampling;
	_n_sampling_iterations = n_sampling_iterations;
	_start_stretch();
	return _has_report ? &_report : nullptr;
}

const TReport &TRecorder::finish() {
	if (_length > 0) { return _make_report(); }
	_report = {.phase = _phase, .burnin_round = _round, .iterations = 0, .rows = {}};
	return _report;
}

const TReport &TRecorder::_make_report() {
	_report.phase        = _phase;
	_report.burnin_round = _round;
	_report.iterations   = _length;
	_report.rows.clear();
	for (const auto &quantity : _quantities) {
		_report.rows.push_back({quantity.name, summarize(quantity.values, quantity.kind, _phase),
		                        quantity.held, quantity.kind});
	}
	_has_report = true;
	_write_report();
	_log_report();
	return _report;
}

void TRecorder::_write_report() {
	if (!_file.isOpen()) {
		_file.open(_filename,
		           {"phase", "burnin_round", "iterations", "quantity", "mean", "sd", "split_rhat",
		            "effective_sample_size", "move_rate", "flags"},
		           "\t");
	}

	const bool is_burnin    = _report.phase == TPhase::burnin;
	const std::string phase = is_burnin ? "burnin" : "sampling";
	const std::string round = is_burnin ? std::to_string(_report.burnin_round) : "NA";
	for (const auto &row : _report.rows) {
		const TSummary &summary = row.summary;
		_file.writeln(phase, round, _report.iterations, row.name, format_value(summary.mean),
		              format_value(summary.sd), format_value(summary.split_rhat),
		              format_value(summary.effective_sample_size), format_value(summary.move_rate),
		              format_flags(row));
	}
	// A crash must not take the rows of earlier reports with it.
	_file.flush();
}

void TRecorder::_log_report() const {
	auto &log                 = coretools::instances::logfile();
	const std::string stretch = _report.phase == TPhase::burnin
	                                ? fmt::format("burn-in round {}", _report.burnin_round)
	                                : std::string("sampling");
	log.startIndent("Convergence diagnostics of ", stretch, ", over ", _report.iterations,
	                " iterations:");
	for (const auto &row : _report.rows) {
		const TSummary &summary = row.summary;
		log.list(row.name, ": mean ", round_value(summary.mean), ", sd ", round_value(summary.sd),
		         ", split R-hat ", round_value(summary.split_rhat), ", effective sample size ",
		         round_value(summary.effective_sample_size), ", move rate ",
		         round_value(summary.move_rate), ", flags ", format_flags(row));
	}
	const auto problems = describe_problems(_report);
	for (const auto &problem : problems) { log.list(problem.name, ": ", problem.quantities); }
	if (problems.empty()) { log.list(no_problem_sentence); }
	log.endIndent();
}

} // namespace diagnostics
