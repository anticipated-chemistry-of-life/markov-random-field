#include "diagnostics/TRecorder.h"

#include <fmt/format.h>

#include <optional>

namespace diagnostics {

namespace {

/// The shortest text that reads back as the same number.
std::string format_value(std::optional<double> value) {
	return value ? fmt::format("{}", *value) : "NA";
}

} // namespace

void TRecorder::monitor(std::string name, TKind kind, std::function<double()> read) {
	_quantities.push_back({std::move(name), kind, std::move(read), {}});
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

const TReport *TRecorder::end_burnin() {
	_phase = TPhase::sampling;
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
		_report.rows.push_back({quantity.name, summarize(quantity.values, quantity.kind)});
	}
	_has_report = true;
	_write_report();
	return _report;
}

void TRecorder::_write_report() {
	if (!_file.isOpen()) {
		_file.open(_filename,
		           {"phase", "burnin_round", "iterations", "quantity", "mean", "sd", "move_rate"},
		           "\t");
	}

	const bool is_burnin    = _report.phase == TPhase::burnin;
	const std::string phase = is_burnin ? "burnin" : "sampling";
	const std::string round = is_burnin ? std::to_string(_report.burnin_round) : "NA";
	for (const auto &row : _report.rows) {
		_file.writeln(phase, round, _report.iterations, row.name, format_value(row.summary.mean),
		              format_value(row.summary.sd), format_value(row.summary.move_rate));
	}
	// A crash must not take the rows of earlier reports with it.
	_file.flush();
}

} // namespace diagnostics
