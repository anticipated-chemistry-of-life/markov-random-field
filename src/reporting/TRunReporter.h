//
// What a run tells about its progress, and when.
//
// The reporter holds the recorder of the monitored quantities, the notifier and the timing of the
// reports. The data model calls it from its hooks. The timing goes in messages only, never in the
// diagnostics file.
//
#pragma once

#include "diagnostics/TRecorder.h"
#include "ntfy/TNtfyNotifier.h"
#include "ntfy/report.h"
#include <chrono>
#include <cstddef>
#include <string>
#include <string_view>
#include <utility>

class TRunReporter {
private:
	TNtfyNotifier _notifier;
	diagnostics::TRecorder _recorder;

	/// How long the chain is, as stattools runs it.
	report::TChainLength _chain;

	// A lap runs from one report to the next.
	std::chrono::steady_clock::time_point _lap_start;
	std::chrono::duration<double> _latest_report_interval{0.0};
	double _seconds_per_iteration        = 0.0;
	size_t _reported_sampling_iterations = 0;

	// The report of every sampling iteration, held until the outputs are closed.
	diagnostics::TReport _final_report;

	/// Ends the lap of the latest report, which covered `iterations` new iterations.
	void _end_lap(size_t iterations);

	/// Sends the routine report and schedules the "went silent" alert again.
	void _send_routine(const diagnostics::TReport &report);

public:
	TRunReporter(TNtfySettings notifications, std::string diagnostics_filename)
	    : _notifier(std::move(notifications)), _recorder(std::move(diagnostics_filename)) {}

	/// Takes the monitored quantities of the run.
	[[nodiscard]] diagnostics::TRecorder &recorder() { return _recorder; }

	/// Sends the start message. It fills in the name of the run and the length of the chain.
	void started(report::TRunFacts run);

	/// Starts the clock of the first report.
	void start_clock() { _lap_start = std::chrono::steady_clock::now(); }

	void iteration_finished();
	void burnin_round_finished();
	void burnin_finished();
	void chain_finished() { _final_report = _recorder.finish(); }

	/// What the finished message needs once the model is gone. Destroying the model closes the
	/// output files. `TCore::infer` sends the message after that.
	struct TFinished {
		TNtfyNotifier notifier;
		diagnostics::TReport report;

		/// Sends the finished message and cancels the "went silent" alert.
		void send(double total_seconds, std::string_view output_directory);
	};
	/// Call once, after the chain has run.
	[[nodiscard]] TFinished take_finished() { return {_notifier, std::move(_final_report)}; }
};
