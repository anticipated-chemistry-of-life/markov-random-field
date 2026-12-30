//
// The diagnostics of a monitored quantity, and the recorder that says which iterations they cover.
//

#include "diagnostics/TRecorder.h"
#include "diagnostics/diagnostics.h"
#include "temp_file.h"
#include "gtest/gtest.h"

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

namespace {

using diagnostics::TKind;
using diagnostics::TPhase;
using diagnostics::TRecorder;
using diagnostics::TReport;

/// A parameter as the recorder sees one.
struct TFakeParameter {
	bool updated = true;
	double held  = 0.0;
	[[nodiscard]] bool isUpdated() const { return updated; }
	[[nodiscard]] double value(size_t) const { return held; }
};

TEST(Diagnostics, mean_sd_and_move_rate_of_a_known_series) {
	const std::vector<double> values{1.0, 1.0, 3.0, 3.0, 7.0};
	const auto summary = diagnostics::summarize(values, TKind::scalar_parameter);

	EXPECT_DOUBLE_EQ(summary.mean, 3.0);
	EXPECT_DOUBLE_EQ(summary.sd.value(), std::sqrt(6.0));
	EXPECT_DOUBLE_EQ(summary.move_rate.value(), 0.5);
}

TEST(Diagnostics, a_field_count_has_no_move_rate) {
	const std::vector<double> values{4.0, 5.0};
	EXPECT_FALSE(diagnostics::summarize(values, TKind::field_count).move_rate.has_value());
}

TEST(Diagnostics, one_value_has_neither_sd_nor_move_rate) {
	const std::vector<double> values{4.0};
	const auto summary = diagnostics::summarize(values, TKind::scalar_parameter);

	EXPECT_DOUBLE_EQ(summary.mean, 4.0);
	EXPECT_FALSE(summary.sd.has_value());
	EXPECT_FALSE(summary.move_rate.has_value());
}

/// A recorder over one parameter that reads 1, 2, 3, ... at successive iterations.
struct TCountingChain {
	TTempFile file{"diagnostics.tsv"};
	TFakeParameter parameter;
	TRecorder recorder;

	explicit TCountingChain(size_t n_sampling) : recorder(n_sampling, file.path()) {
		recorder.monitor_parameter("omega", &parameter);
	}

	const TReport *iterate() {
		parameter.held += 1.0;
		return recorder.record();
	}
};

TEST(Recorder, a_burnin_report_covers_the_latest_round_only) {
	TCountingChain chain(100);
	for (int i = 0; i < 4; ++i) { EXPECT_EQ(chain.iterate(), nullptr); }
	ASSERT_NE(chain.recorder.end_burnin_round(), nullptr);
	for (int i = 0; i < 4; ++i) { EXPECT_EQ(chain.iterate(), nullptr); }
	const TReport *report = chain.recorder.end_burnin_round();

	ASSERT_NE(report, nullptr);
	EXPECT_EQ(report->phase, TPhase::burnin);
	EXPECT_EQ(report->burnin_round, 2u);
	EXPECT_EQ(report->iterations, 4u);
	EXPECT_DOUBLE_EQ(report->rows.at(0).summary.mean, 6.5);
	EXPECT_EQ(chain.recorder.end_burnin(), report);
}

TEST(Recorder, a_sampling_report_covers_every_iteration_since_the_burnin) {
	TCountingChain chain(25);
	chain.iterate();
	chain.recorder.end_burnin_round();
	chain.recorder.end_burnin();
	chain.parameter.held = 0.0;

	std::vector<size_t> covered;
	std::vector<double> means;
	for (int i = 0; i < 25; ++i) {
		if (const TReport *report = chain.iterate()) {
			EXPECT_EQ(report->phase, TPhase::sampling);
			covered.push_back(report->iterations);
			means.push_back(report->rows.at(0).summary.mean);
		}
	}
	const TReport &last = chain.recorder.finish();

	// every tenth of 25 but the last one, which the finished chain reports
	EXPECT_EQ(covered, (std::vector<size_t>{3, 5, 8, 10, 13, 15, 18, 20, 23}));
	EXPECT_DOUBLE_EQ(means.front(), 2.0);
	EXPECT_EQ(last.iterations, 25u);
	EXPECT_DOUBLE_EQ(last.rows.at(0).summary.mean, 13.0);
}

TEST(Recorder, a_chain_of_fewer_than_ten_iterations_reports_once_per_iteration) {
	TCountingChain chain(3);
	EXPECT_EQ(chain.recorder.end_burnin(), nullptr);

	std::vector<size_t> covered;
	for (int i = 0; i < 3; ++i) {
		if (const TReport *report = chain.iterate()) { covered.push_back(report->iterations); }
	}
	covered.push_back(chain.recorder.finish().iterations);

	EXPECT_EQ(covered, (std::vector<size_t>{1, 2, 3}));
}

TEST(Recorder, the_file_has_a_row_per_report_and_monitored_quantity) {
	TTempFile file("diagnostics.tsv");
	TFakeParameter omega{.held = 0.25};
	TFakeParameter fixed{.updated = false, .held = 2.0};
	{
		TRecorder recorder(1, file.path());
		recorder.monitor("field_ones", TKind::field_count, [] { return 4199876.0; });
		recorder.monitor_parameter("omega", &omega);
		recorder.monitor_parameter("epsilon", &fixed);
		recorder.record();
		recorder.record();
		recorder.end_burnin_round();
		recorder.end_burnin();
		recorder.record();
		recorder.finish();
	}

	EXPECT_EQ(file.content(), "phase\tburnin_round\titerations\tquantity\tmean\tsd\tmove_rate\n"
	                          "burnin\t1\t2\tfield_ones\t4199876\t0\tNA\n"
	                          "burnin\t1\t2\tomega\t0.25\t0\t0\n"
	                          "sampling\tNA\t1\tfield_ones\t4199876\tNA\tNA\n"
	                          "sampling\tNA\t1\tomega\t0.25\tNA\tNA\n");
}

} // namespace
