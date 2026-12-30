#include "reporting/TRunReporter.h"

#include "coretools/Main/TParameters.h"

namespace {

/// stattools has read these three and stored the default of each one not given, so they are the
/// numbers the chain runs. It reads them as doubles, to allow for '1e4'.
report::TChainLength read_chain_length() {
	const auto &parameters = coretools::instances::parameters();
	return {static_cast<size_t>(parameters.get<double>("numBurnin")),
	        static_cast<size_t>(parameters.get<double>("burnin")),
	        static_cast<size_t>(parameters.get<double>("iterations"))};
}

} // namespace

void TRunReporter::started(report::TRunFacts run) {
	_chain                = read_chain_length();
	run.name              = _notifier.run_name();
	run.iterations        = _chain.sampling_iterations;
	run.burnin_rounds     = _chain.burnin_rounds;
	run.burnin_iterations = _chain.burnin_iterations;
	_notifier.send(report::started(run));
}

void TRunReporter::_end_lap(size_t iterations) {
	const auto now          = std::chrono::steady_clock::now();
	_latest_report_interval = now - _lap_start;
	_lap_start              = now;
	_seconds_per_iteration  = _latest_report_interval.count() / static_cast<double>(iterations);
}

void TRunReporter::_send_routine(const diagnostics::TReport &report) {
	_notifier.send(report::routine(_notifier.run_name(), report, _chain, _seconds_per_iteration));
	_notifier.send(report::went_silent(_notifier.run_name(), _latest_report_interval));
}

void TRunReporter::iteration_finished() {
	_notifier.send_held_alert();
	if (const auto *report = _recorder.record()) {
		_end_lap(report->iterations - _reported_sampling_iterations);
		_reported_sampling_iterations = report->iterations;
		_send_routine(*report);
	}
}

void TRunReporter::burnin_round_finished() {
	if (const auto *report = _recorder.end_burnin_round()) {
		_end_lap(report->iterations);
		// The last round is reported by the message that the burn-in finished.
		if (report->burnin_round < _chain.burnin_rounds) { _send_routine(*report); }
	}
}

void TRunReporter::burnin_finished() {
	if (const auto *report = _recorder.end_burnin(_chain.sampling_iterations)) {
		_notifier.send(
		    report::burnin_finished(_notifier.run_name(), *report, _chain, _seconds_per_iteration));
		_notifier.send(report::went_silent_after_burnin(
		    _notifier.run_name(), _latest_report_interval, _seconds_per_iteration, _chain));
	}
	// Sampling starts next.
	start_clock();
}

void TRunReporter::TFinished::send(double total_seconds, std::string_view output_directory) {
	notifier.send(report::finished(notifier.run_name(), report, total_seconds, output_directory));
	notifier.cancel_silent_alert();
}
