//
// The diagnostics of a monitored quantity, and the recorder that says which iterations they cover.
//

#include "diagnostics/TRecorder.h"
#include "diagnostics/diagnostics.h"
#include "diagnostics/problems.h"
#include "temp_file.h"
#include "gtest/gtest.h"

#include <cmath>
#include <cstddef>
#include <random>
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
	const auto summary = diagnostics::summarize(values, TKind::scalar_parameter, TPhase::burnin);

	EXPECT_DOUBLE_EQ(summary.mean, 3.0);
	EXPECT_DOUBLE_EQ(summary.sd.value(), std::sqrt(6.0));
	EXPECT_DOUBLE_EQ(summary.move_rate.value(), 0.5);
}

TEST(Diagnostics, a_field_count_has_no_move_rate) {
	const std::vector<double> values{4.0, 5.0};
	EXPECT_FALSE(
	    diagnostics::summarize(values, TKind::field_count, TPhase::burnin).move_rate.has_value());
}

TEST(Diagnostics, one_value_has_neither_sd_nor_move_rate) {
	const std::vector<double> values{4.0};
	const auto summary = diagnostics::summarize(values, TKind::scalar_parameter, TPhase::burnin);

	EXPECT_DOUBLE_EQ(summary.mean, 4.0);
	EXPECT_FALSE(summary.sd.has_value());
	EXPECT_FALSE(summary.move_rate.has_value());
}

/// An AR(1) series of unit variance. Its autocorrelation time is (1 + phi) / (1 - phi).
std::vector<double> ar1(double phi, size_t n, unsigned seed) {
	std::mt19937 generator(seed);
	std::normal_distribution<double> normal;
	std::vector<double> values(n);
	values[0] = normal(generator);
	for (size_t i = 1; i < n; ++i) {
		values[i] = phi * values[i - 1] + std::sqrt(1.0 - phi * phi) * normal(generator);
	}
	return values;
}

diagnostics::TSummary sampled(const std::vector<double> &values) {
	return diagnostics::summarize(values, TKind::scalar_parameter, TPhase::sampling);
}

TEST(Diagnostics, an_independent_series_has_an_rhat_of_one_and_an_ess_of_its_length) {
	const auto summary = sampled(ar1(0.0, 10000, 1));

	EXPECT_NEAR(summary.split_rhat.value(), 1.0, 0.005);
	EXPECT_NEAR(summary.effective_sample_size.value(), 10000.0, 500.0);
	EXPECT_FALSE(summary.still_drifting);
	EXPECT_FALSE(summary.barely_moving);
	EXPECT_FALSE(summary.too_few_draws);
}

TEST(Diagnostics, an_ar1_series_has_its_known_autocorrelation_time) {
	const double phi   = 0.9;
	const auto summary = sampled(ar1(phi, 200000, 2));
	const double tau   = 200000.0 / summary.effective_sample_size.value();

	EXPECT_NEAR(tau, (1.0 + phi) / (1.0 - phi), 1.0);
}

TEST(Diagnostics, the_ess_is_that_of_the_mixing_analysis) {
	// effective_sample_size of model_validation/src/mixing/traces.py gives these values.
	const std::vector<double> values{2, 3, 5, 4, 6, 7, 7, 8, 6, 5, 4, 4, 3, 1, 2, 2};
	EXPECT_NEAR(sampled(values).effective_sample_size.value(), 4.115717707757509, 1e-9);
}

TEST(Diagnostics, a_steady_trend_is_still_drifting) {
	std::vector<double> values = ar1(0.0, 1000, 3);
	for (size_t i = 0; i < values.size(); ++i) { values[i] += 0.005 * static_cast<double>(i); }

	EXPECT_TRUE(sampled(values).still_drifting);
}

TEST(Diagnostics, an_extreme_first_value_does_not_hide_a_trend) {
	std::vector<double> values = ar1(0.0, 1000, 4);
	for (size_t i = 0; i < values.size(); ++i) { values[i] += 0.005 * static_cast<double>(i); }
	// The plain split R-hat of this series is near 1: the first value swamps the variance.
	values[0] = 1e6;

	EXPECT_TRUE(sampled(values).still_drifting);
}

TEST(Diagnostics, a_stuck_parameter_is_barely_moving_and_nothing_else) {
	// One step in 100: it drifts and has few draws, but neither is reported.
	std::vector<double> values(101, 1.0);
	for (size_t i = 50; i < values.size(); ++i) { values[i] = 2.0; }
	const auto summary = sampled(values);

	EXPECT_TRUE(summary.barely_moving);
	EXPECT_FALSE(summary.still_drifting);
	EXPECT_FALSE(summary.too_few_draws);
	EXPECT_FALSE(summary.split_rhat.has_value());
	EXPECT_FALSE(summary.effective_sample_size.has_value());
}

TEST(Diagnostics, constant_and_very_short_series_have_no_rhat_and_no_ess) {
	const std::vector<std::vector<double>> series{
	    std::vector<double>(100, 3.0), {1.0}, {1.0, 2.0}, {1.0, 2.0, 3.0}};
	for (const auto &values : series) {
		const auto summary = diagnostics::summarize(values, TKind::field_count, TPhase::sampling);
		EXPECT_FALSE(summary.split_rhat.has_value());
		EXPECT_FALSE(summary.effective_sample_size.has_value());
		EXPECT_FALSE(summary.still_drifting);
		EXPECT_FALSE(summary.too_few_draws);
	}
}

TEST(Diagnostics, a_tied_series_has_no_nan) {
	// Every value is tied, and the middle one of the odd length is the only one that differs.
	const std::vector<double> middle{1.0, 1.0, 2.0, 1.0, 1.0};
	const std::vector<double> alternating{1.0, 2.0, 1.0, 2.0, 1.0, 2.0, 1.0, 2.0};
	// Each half is constant, so the halves disagree without any spread inside them.
	const std::vector<double> step{1.0, 1.0, 1.0, 2.0, 2.0, 2.0};
	for (const auto &values : {middle, alternating, step}) {
		const auto summary = diagnostics::summarize(values, TKind::field_count, TPhase::sampling);
		EXPECT_FALSE(std::isnan(summary.split_rhat.value_or(0.0)));
		EXPECT_FALSE(std::isnan(summary.effective_sample_size.value_or(0.0)));
	}
	EXPECT_TRUE(diagnostics::summarize(step, TKind::field_count, TPhase::sampling).still_drifting);
}

TEST(Diagnostics, too_few_draws_is_a_flag_of_sampling_only) {
	const std::vector<double> values = ar1(0.0, 50, 5);
	EXPECT_TRUE(sampled(values).too_few_draws);
	EXPECT_FALSE(
	    diagnostics::summarize(values, TKind::scalar_parameter, TPhase::burnin).too_few_draws);
}

TReport::TRow row_of(std::string name, const std::vector<double> &values,
                     TKind kind = TKind::scalar_parameter) {
	return {std::move(name), diagnostics::summarize(values, kind, TPhase::sampling), false};
}

TEST(Problems, a_report_without_flags_has_no_problem) {
	const TReport report{.phase        = TPhase::sampling,
	                     .burnin_round = 1,
	                     .iterations   = 1000,
	                     .rows         = {row_of("omega", ar1(0.0, 1000, 6))}};

	EXPECT_TRUE(diagnostics::describe_problems(report).empty());
	EXPECT_EQ(diagnostics::no_problem_sentence,
	          "No sign of non-convergence in the monitored quantities");
}

TEST(Problems, each_problem_names_its_quantities_in_words) {
	std::vector<double> trend = ar1(0.0, 1000, 7);
	for (size_t i = 0; i < trend.size(); ++i) { trend[i] += 0.01 * static_cast<double>(i); }
	std::vector<double> stuck(1001, 1.0);
	stuck[500] = 2.0;
	const TReport report{.phase        = TPhase::sampling,
	                     .burnin_round = 1,
	                     .iterations   = 1000,
	                     .rows = {row_of("field_ones", trend, TKind::field_count),
	                              row_of("leaf_pairs_bucket2", trend, TKind::field_count),
	                              row_of("epsilon", stuck), row_of("contamination_proba", stuck)}};

	const auto problems = diagnostics::describe_problems(report);

	ASSERT_EQ(problems.size(), 3u);
	EXPECT_EQ(problems[0].name, "Still drifting");
	EXPECT_EQ(problems[0].quantities, "ones in field, both trees one");
	EXPECT_EQ(problems[1].name, "Barely moving");
	EXPECT_EQ(problems[1].quantities, "epsilon (0.2%), contamination (0.2%)");
	EXPECT_EQ(problems[2].name, "Too few draws");
	EXPECT_EQ(problems[2].quantities, "ones in field, both trees one");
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
		recorder.monitor("field_ones", TKind::field_count, [] { return 4199876.0; }, true);
		recorder.monitor_parameter("omega", &omega);
		recorder.monitor_parameter("epsilon", &fixed);
		recorder.record();
		recorder.record();
		recorder.end_burnin_round();
		recorder.end_burnin();
		recorder.record();
		recorder.finish();
	}

	const std::string header = "phase\tburnin_round\titerations\tquantity\tmean\tsd\tsplit_rhat\t"
	                           "effective_sample_size\tmove_rate\tflags\n";
	EXPECT_EQ(file.content(), header +
	                              "burnin\t1\t2\tfield_ones\t4199876\t0\tNA\tNA\tNA\theld\n"
	                              "burnin\t1\t2\tomega\t0.25\t0\tNA\tNA\t0\tbarely_moving\n"
	                              "sampling\tNA\t1\tfield_ones\t4199876\tNA\tNA\tNA\tNA\theld\n"
	                              "sampling\tNA\t1\tomega\t0.25\tNA\tNA\tNA\tNA\tnone\n");
}

} // namespace

TEST(Diagnostics, trend_is_the_mean_of_eight_consecutive_blocks) {
	std::vector<double> values(16);
	for (size_t i = 0; i < values.size(); ++i) { values[i] = static_cast<double>(i); }

	const auto summary = diagnostics::summarize(values, TKind::field_count, TPhase::burnin);

	EXPECT_EQ(summary.trend, (std::vector<double>{0.5, 2.5, 4.5, 6.5, 8.5, 10.5, 12.5, 14.5}));
}

TEST(Diagnostics, short_series_has_one_trend_point_per_value_and_one_value_none) {
	const std::vector<double> values{3.0, 1.0, 2.0};
	EXPECT_EQ(diagnostics::summarize(values, TKind::field_count, TPhase::burnin).trend, values);

	const std::vector<double> one{3.0};
	EXPECT_TRUE(diagnostics::summarize(one, TKind::field_count, TPhase::burnin).trend.empty());
}
