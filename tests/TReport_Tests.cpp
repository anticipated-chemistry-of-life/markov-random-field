#include "ntfy/report.h"
#include "gtest/gtest.h"
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace {

report::TRunFacts facts() {
	report::TRunFacts run;
	run.name              = "fabaceae / tau-0.1";
	run.trees             = {{"species", 31}, {"molecules", 63}};
	run.data_sources      = {"LOTUS", "mass spec"};
	run.mass_spec         = report::TMassSpecFacts{12, 345, 0.1, 1.0};
	run.iterations        = 10000;
	run.burnin_rounds     = 10;
	run.burnin_iterations = 1000;
	run.threads           = 8;
	run.seed              = 42;
	run.commit            = "1a2b3c4d5e6f";
	return run;
}

} // namespace

TEST(Report, started_message_names_the_run_and_what_was_launched) {
	const auto message = report::started(facts());

	EXPECT_EQ(message.title, "fabaceae / tau-0.1 · started");
	EXPECT_EQ(message.body, "- species: 31 leaves\n"
	                        "- molecules: 63 leaves\n"
	                        "- data: LOTUS, mass spec\n"
	                        "- mass spec: 12 runs, 345 features, τ = 0.1, ρ = 1\n"
	                        "- 10000 iterations after 10 burn-in rounds of 1000\n"
	                        "- 8 threads, seed 42\n"
	                        "- commit 1a2b3c4d5e6f");
	EXPECT_EQ(message.priority, 3);
	EXPECT_TRUE(message.markdown);
}

TEST(Report, started_message_leaves_out_mass_spec_in_a_build_without_it) {
	auto run         = facts();
	run.data_sources = {"LOTUS"};
	run.mass_spec.reset();

	const auto body = report::started(run).body;

	EXPECT_EQ(body.find("mass spec"), std::string::npos) << body;
	EXPECT_EQ(body.find("τ"), std::string::npos) << body;
	EXPECT_EQ(body.find("ρ"), std::string::npos) << body;
}

TEST(Report, started_message_of_a_chain_without_burnin_says_so) {
	auto run          = facts();
	run.burnin_rounds = 0;

	const auto body = report::started(run).body;

	EXPECT_NE(body.find("- 10000 iterations, no burn-in\n"), std::string::npos) << body;
}

namespace {

using diagnostics::TPhase;
using diagnostics::TReport;

/// A healthy row: nothing flagged.
TReport::TRow row(std::string name, double mean, std::optional<double> move_rate = 0.3) {
	TReport::TRow result;
	result.name                          = std::move(name);
	result.summary.mean                  = mean;
	result.summary.sd                    = 0.5;
	result.summary.split_rhat            = 1.01;
	result.summary.effective_sample_size = 250.0;
	result.summary.move_rate             = move_rate;
	result.summary.trend                 = {1, 2, 3, 4, 5, 6, 7, 8};
	// A field count has no move rate.
	if (!move_rate) { result.kind = diagnostics::TKind::field_count; }
	return result;
}

TReport burnin_report(size_t round) {
	TReport report;
	report.phase        = TPhase::burnin;
	report.burnin_round = round;
	report.iterations   = 1000;
	report.rows         = {row("field_ones", 4.2e6, std::nullopt), row("omega", 0.0123)};
	return report;
}

constexpr report::TChainLength chain{10, 1000, 10000};

/// The number of characters a fixed-width font shows. A combining mark takes no column.
size_t width(std::string_view text) {
	size_t n = 0;
	for (size_t i = 0; i < text.size(); ++i) {
		const auto byte = static_cast<unsigned char>(text[i]);
		if ((byte & 0xC0) == 0x80 || byte == 0xCC) { continue; }
		++n;
	}
	return n;
}

/// The lines inside the code blocks.
std::vector<std::string> table_lines(const std::string &body) {
	std::vector<std::string> lines;
	std::istringstream stream(body);
	bool inside = false;
	for (std::string line; std::getline(stream, line);) {
		if (line == "```") {
			inside = !inside;
		} else if (inside) {
			lines.push_back(line);
		}
	}
	return lines;
}

} // namespace

TEST(Report, routine_burnin_report_is_quiet_updates_one_notification_and_reads_as_the_layout) {
	const auto message = report::routine("fabaceae / tau-0.1", burnin_report(4), chain, 1.11);

	EXPECT_EQ(message.title, "fabaceae / tau-0.1 · burn-in 4/10");
	// 6 rounds of 1000 and 10000 sampling iterations at 1.11 s are 17760 s.
	EXPECT_EQ(message.body, "No sign of non-convergence in the monitored quantities\n"
	                        "\n"
	                        "**About 4 h 56 min left** · 1.11 s per iteration\n"
	                        "\n"
	                        "```\n"
	                        "             trend       R̂   ESS  move\n"
	                        "ones field   ▁▂▃▄▅▆▇█ 1.01   250\n"
	                        "omega        ▁▂▃▄▅▆▇█ 1.01   250   30%\n"
	                        "```\n"
	                        "\n"
	                        "```\n"
	                        "             mean     sd\n"
	                        "ones field   4.20M    0.500\n"
	                        "omega        0.0123   0.500\n"
	                        "```");
	EXPECT_EQ(message.priority, 2);
	EXPECT_EQ(message.tags, std::vector<std::string>{"hourglass_flowing_sand"});
	EXPECT_EQ(message.sequence, "progress");
	EXPECT_TRUE(message.markdown);
}

TEST(Report, problems_come_first_in_words_and_a_flagged_report_carries_a_warning) {
	auto report                           = burnin_report(4);
	report.rows[0].summary.still_drifting = true;
	auto stuck                            = row("contamination_proba", 0.1, 0.003);
	stuck.summary.barely_moving           = true;
	stuck.summary.split_rhat.reset();
	stuck.summary.effective_sample_size.reset();
	report.rows.push_back(stuck);

	const auto message = report::routine("run", report, chain, 1.0);

	EXPECT_TRUE(message.body.starts_with("**Still drifting:** ones in field\n\n"
	                                     "**Barely moving:** contamination (0.3%)\n\n**About "))
	    << message.body;
	EXPECT_NE(message.body.find("contamin.    ▁▂▃▄▅▆▇█    –     –  0.3%\n"), std::string::npos)
	    << message.body;
	EXPECT_EQ(message.body.find("No sign"), std::string::npos) << message.body;
	EXPECT_EQ(message.priority, 2);
	EXPECT_EQ(message.tags, std::vector<std::string>{"warning"});
}

TEST(Report, burnin_finished_is_its_own_message_and_loud_only_when_flagged) {
	auto report = burnin_report(10);

	const auto clean = report::burnin_finished("run", report, chain, 1.0);
	EXPECT_EQ(clean.title, "run · burn-in finished");
	EXPECT_EQ(clean.priority, 3);
	EXPECT_EQ(clean.tags, std::vector<std::string>{"white_check_mark"});
	EXPECT_EQ(clean.sequence, "burnin-finished");
	// Only the sampling iterations are left.
	EXPECT_NE(clean.body.find("**About 2 h 46 min left**"), std::string::npos) << clean.body;

	report.rows[1].summary.still_drifting = true;
	const auto flagged                    = report::burnin_finished("run", report, chain, 1.0);
	EXPECT_EQ(flagged.priority, 4);
	EXPECT_EQ(flagged.tags, std::vector<std::string>{"warning"});
}

TEST(Report, sampling_reports_count_tenths_and_the_iterations_left) {
	auto report       = burnin_report(10);
	report.phase      = TPhase::sampling;
	report.iterations = 3000;

	const auto message = report::routine("run", report, chain, 0.01);

	EXPECT_EQ(message.title, "run · sampling 3/10");
	EXPECT_NE(message.body.find("**About 1 min 10 s left** · 10 ms per iteration"),
	          std::string::npos)
	    << message.body;
}

TEST(Report, finished_message_of_a_chain_without_sampling_iterations_says_so) {
	const diagnostics::TReport none{.phase = TPhase::sampling, .burnin_round = 10, .rows = {}};

	const auto message = report::finished("run", none, 60.0, "/d");

	EXPECT_EQ(message.body, "No sampling iteration was run\n\n"
	                        "**Finished in 1 min 0 s**\n\n"
	                        "Output: `/d`");
}

TEST(Report, finished_message_gives_the_duration_and_the_output_directory) {
	auto report       = burnin_report(10);
	report.phase      = TPhase::sampling;
	report.iterations = 10000;

	const auto message = report::finished("run", report, 15150.0, "/data/out_dir");

	EXPECT_EQ(message.title, "run · finished");
	EXPECT_TRUE(message.body.starts_with(
	    "No sign of non-convergence in the monitored quantities\n\n**Finished in 4 h 12 min**\n\n"))
	    << message.body;
	EXPECT_TRUE(message.body.ends_with("\n\nOutput: `/data/out_dir`")) << message.body;
	EXPECT_EQ(message.priority, 3);
	EXPECT_EQ(message.tags, std::vector<std::string>{"tada"});
	EXPECT_EQ(message.sequence, "finished");

	report.rows[0].summary.too_few_draws = true;
	const auto flagged                   = report::finished("run", report, 1.0, "/d");
	EXPECT_EQ(flagged.priority, 4);
	EXPECT_EQ(flagged.tags, std::vector<std::string>{"warning"});
}

TEST(Report, held_and_absent_values_and_infinite_rhat_are_shown_without_nan) {
	auto report                       = burnin_report(2);
	report.rows[0]                    = row("leaf_pairs_bucket2", 12.0, std::nullopt);
	report.rows[0].held               = true;
	report.rows[1].summary.split_rhat = std::numeric_limits<double>::infinity();
	auto single                       = row("epsilon", 0.25);
	single.summary.move_rate.reset();
	single.summary.sd.reset();
	single.summary.split_rhat.reset();
	single.summary.effective_sample_size.reset();
	single.summary.trend.clear();
	report.rows.push_back(single);
	auto flat          = row("epsilon_simple_model", 0.5, 1.0);
	flat.summary.trend = {0.5, 0.5, 0.5};
	report.rows.push_back(flat);

	const auto lines = table_lines(report::routine("run", report, chain, 1.0).body);

	ASSERT_EQ(lines.size(), 10u);
	EXPECT_EQ(lines[1], "both trees   held");
	EXPECT_EQ(lines[2], "omega        ▁▂▃▄▅▆▇█  inf   250   30%");
	EXPECT_EQ(lines[3], "epsilon      –           –     –     –");
	EXPECT_EQ(lines[4], "ε simple     ▁▁▁      1.01   250  100%");
	EXPECT_EQ(lines[8], "epsilon      0.250    –");
}

TEST(Report, largest_build_keeps_to_the_width_and_the_byte_limit) {
	TReport report = burnin_report(3);
	report.rows.clear();
	for (const auto *name :
	     {"field_ones", "leaf_pairs_bucket2", "omega", "gamma_species_of_a_very_long_tree_name",
	      "gamma_molecules", "epsilon", "epsilon_simple_model", "contamination_proba",
	      "species_of_a_very_long_tree_name_mean_log_nu", "molecules_mean_log_nu",
	      "species_of_a_very_long_tree_name_var_log_nu", "molecules_var_log_nu"}) {
		auto worst                          = row(name, -1.23456e-7, 0.001);
		worst.summary.sd                    = 9.87654e11;
		worst.summary.split_rhat            = 12345.0;
		worst.summary.effective_sample_size = 9.9e6;
		worst.summary.still_drifting        = true;
		worst.summary.barely_moving         = true;
		worst.summary.too_few_draws         = true;
		report.rows.push_back(worst);
	}
	const std::string long_name(5000, 'n');
	const std::string long_directory = "/" + std::string(5000, 'd') + "/tail";

	for (const auto &message : {report::routine(long_name, report, chain, 1.0),
	                            report::finished(long_name, report, 1e7, long_directory)}) {
		EXPECT_LT(message.body.size(), 4096u);
		EXPECT_LE(width(message.title), 100u) << message.title;
		for (const auto &line : table_lines(message.body)) { EXPECT_LE(width(line), 40u) << line; }
	}
	const auto finished = report::finished("run", report, 1.0, long_directory);
	EXPECT_TRUE(finished.body.ends_with("/tail`")) << finished.body;
}

TEST(Report, long_run_names_keep_the_launch_name_at_their_end) {
	const std::string name = "inference-" + std::string(200, 'x') + " / tau-0.1";

	const auto title = report::title(name, "finished");

	EXPECT_TRUE(title.starts_with("inference-")) << title;
	EXPECT_TRUE(title.ends_with("x / tau-0.1 · finished")) << title;
	EXPECT_LE(width(title), 100u) << title;
}

TEST(Report, went_silent_alert_waits_three_report_intervals) {
	const auto message = report::went_silent("fabaceae / tau-0.1", std::chrono::seconds(400));

	EXPECT_EQ(message.title, "fabaceae / tau-0.1 · went silent");
	EXPECT_EQ(message.body, "No report for 20 min 0 s. The machine may be down or offline.");
	EXPECT_EQ(message.delay, std::chrono::seconds(1200));
	EXPECT_EQ(message.priority, 4);
	EXPECT_EQ(message.sequence, "silent");
}

TEST(Report, went_silent_delay_keeps_to_the_limits_of_ntfy) {
	using std::chrono::duration;
	using std::chrono::seconds;

	// 10 seconds and 3 days.
	EXPECT_EQ(report::went_silent("run", duration<double>(0.001)).delay, seconds(10));
	EXPECT_EQ(report::went_silent("run", duration<double>(3.4)).delay, seconds(11));
	EXPECT_EQ(report::went_silent("run", seconds(86400)).delay, seconds(259200));
	EXPECT_EQ(report::went_silent("run", seconds(1'000'000)).delay, seconds(259200));
}

TEST(Report, went_silent_alert_of_the_last_burnin_round_waits_for_a_tenth_of_sampling) {
	// A tenth of 50,000 iterations takes five times as long as a burn-in round of 1,000.
	const report::TChainLength long_chain{10, 1000, 50000};
	const report::TChainLength short_chain{10, 1000, 2000};
	const std::chrono::seconds round(1000);

	EXPECT_EQ(report::went_silent_after_burnin("run", round, 1.0, long_chain).delay,
	          std::chrono::seconds(15000));
	EXPECT_EQ(report::went_silent_after_burnin("run", round, 1.0, short_chain).delay,
	          std::chrono::seconds(3000));
}
