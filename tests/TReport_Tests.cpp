#include "ntfy/report.h"
#include "gtest/gtest.h"
#include <string>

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
