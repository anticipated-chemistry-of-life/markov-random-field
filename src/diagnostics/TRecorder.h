//
// The record of every monitored quantity, and the reports read from it.
//
// The recorder holds the values of one stretch: the latest burn-in round, or every sampling
// iteration so far. Each report also goes to <prefix>_diagnostics.tsv. The file holds no timing,
// so identical chains write identical files.
//
#pragma once

#include "coretools/Files/TOutputFile.h"
#include "diagnostics/diagnostics.h"
#include <cstddef>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace diagnostics {

struct TReport {
	struct TRow {
		std::string name;
		TSummary summary;
		/// The run holds what the quantity counts, so it is constant.
		bool held  = false;
		TKind kind = TKind::scalar_parameter;
	};

	TPhase phase        = TPhase::burnin;
	/// Counted from 1. It means nothing in a sampling report.
	size_t burnin_round = 0;
	/// The number of iterations of the stretch.
	size_t iterations   = 0;
	std::vector<TRow> rows;
};

class TRecorder {
private:
	struct TQuantity {
		std::string name;
		TKind kind;
		std::function<double()> read;
		bool held;
		std::vector<double> values;
	};

	std::vector<TQuantity> _quantities;
	/// Set when sampling starts.
	size_t _n_sampling_iterations = 0;
	std::string _filename;
	coretools::TOutputFile _file;

	TPhase _phase    = TPhase::burnin;
	size_t _round    = 0;
	size_t _length   = 0;
	bool _has_report = false;
	TReport _report;

	void _start_stretch();
	const TReport &_make_report();
	void _write_report();
	void _log_report() const;

public:
	/// The file opens with the first report, so a run that records nothing writes none.
	explicit TRecorder(std::string filename) : _filename(std::move(filename)) {}

	/// Adds a monitored quantity. `read` gives its value at the current iteration. `held` says
	/// that the run holds what it counts.
	void monitor(std::string name, TKind kind, std::function<double()> read, bool held = false);

	/// Adds a scalar parameter, unless its update is switched off.
	template<typename Parameter>
	void monitor_parameter(std::string name, Parameter *parameter, size_t index = 0) {
		if (!parameter->isUpdated()) { return; }
		monitor(std::move(name), TKind::scalar_parameter,
		        [parameter, index] { return static_cast<double>(parameter->value(index)); });
	}

	// A report stays valid until the next call that makes one.

	/// Records one iteration. Returns a report at the end of each tenth of the sampling
	/// iterations but the last, and nullptr otherwise.
	const TReport *record();

	/// Reports the burn-in round and starts the next stretch. nullptr for a round without
	/// iterations.
	const TReport *end_burnin_round();

	/// Starts the sampling stretch, which runs for `n_sampling_iterations`. Returns the report of
	/// the last burn-in round, or nullptr if the chain has none.
	const TReport *end_burnin(size_t n_sampling_iterations);

	/// Reports every sampling iteration. It has no rows if there was none.
	const TReport &finish();
};

} // namespace diagnostics
