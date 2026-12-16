#include "coretools/Containers/TNestedVector.h"
#include "coretools/Main/TRandomGenerator.h"
#include "mass_spec/TMassSpecMath.h"
#include "mass_spec/feature_likelihood.h"
#include "mass_spec/msms_run.h"
#include "storages/storage_backend.h"
#include "gtest/gtest.h"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <set>
#include <utility>
#include <vector>

namespace {

/// Every molecule index used by the runs below is smaller than this.
constexpr uint32_t NUMBER_OF_MOLECULES = 8;
constexpr size_t NUMBER_OF_SPECIES     = 3;

/// A filter probability that differs between filters and between molecules, so a factor that
/// looked up the wrong (filter, molecule) pair would show.
double filter_probability(size_t filter, uint32_t molecule) {
	return 0.15 + 0.07 * static_cast<double>(molecule) + 0.1 * static_cast<double>(filter);
}

constexpr double CONTAMINATION = 0.03;

/// Like `filter_probability`, but it stays inside (0, 1) for any number of molecules and filters.
double bounded_filter_probability(size_t filter, uint32_t molecule) {
	return 0.1 + 0.8 * std::fmod(0.13 * static_cast<double>(molecule) +
	                                 0.29 * static_cast<double>(filter),
	                             1.0);
}

using Cell = std::pair<size_t, uint32_t>; // (species leaf, molecule leaf)

/// A {species, molecule} field with exactly `ones` set. Spelled `TFieldStorage`, so the test runs
/// against whichever backend the suite was built with.
TFieldStorage make_field(const std::set<Cell> &ones) {
	TFieldStorage Y(1000, {NUMBER_OF_SPECIES, NUMBER_OF_MOLECULES});
	for (const auto &[species, molecule] : ones) {
		Y.insert_one(Y.get_linear_index_in_container_space({species, molecule}));
	}
	return Y;
}

/// Accepts every proposal, so each update moves the assignments as far as the kernel allows.
class TAcceptAll final : public TAssignmentScorer {
public:
	[[nodiscard]] double log_likelihood_ratio(const TAssignmentProposal &) const override {
		return 1e9;
	}
};

/// Builds a run from one candidate list per feature, every feature starting at the unknown
/// molecule.
TMassSpecRun make_run(std::vector<std::vector<TFeatureLikelihood>> features) {
	TMassSpecRun run;
	for (auto &feature : features) { run.add_likelihood_vector(feature); }
	run.set_probabilities_of_unknowns(std::vector<uint8_t>(run.number_of_features(), 50));
	run.initialize_assignments_to_unknown();
	return run;
}

/// The definition the detected query is a shortcut for: some feature is assigned to `molecule`.
bool detected_by_scan(const TMassSpecRun &run, uint32_t molecule) {
	for (size_t f = 0; f < run.number_of_assignments(); ++f) {
		const auto &a = run.get_current_assignment(f);
		if (!a.is_unknown_molecule() && a.get_molecule_index() == molecule) { return true; }
	}
	return false;
}

/// The runs of the hand-built field:
///   species 0, run A (filter 0): molecules 1 and 4 detected, a third feature at the unknown one
///   species 0, run B (filter 1): molecule 3 detected
///   species 1, one run (filter 0): molecules 0 and 5 detected
///   species 2: no runs
/// so species 0 detects molecule 1 in one run and not in the other, and vice versa for 3.
coretools::TNestedVector<TMassSpecRun> make_runs_per_species() {
	auto run_a = make_run({{TFeatureLikelihood(1, 100), TFeatureLikelihood(2, 120)},
	                       {TFeatureLikelihood(2, 80), TFeatureLikelihood(4, 70)},
	                       {TFeatureLikelihood(6, 60)}});
	run_a.set_current_assignment(0, TFeatureLikelihood(1, 100));
	run_a.set_current_assignment(1, TFeatureLikelihood(4, 70));

	auto run_b = make_run({{TFeatureLikelihood(1, 90), TFeatureLikelihood(3, 110)}});
	run_b.set_filter_index(1);
	run_b.set_current_assignment(0, TFeatureLikelihood(3, 110));

	auto run_c = make_run(
	    {{TFeatureLikelihood(0, 100), TFeatureLikelihood(1, 50)}, {TFeatureLikelihood(5, 30)}});
	run_c.set_current_assignment(0, TFeatureLikelihood(0, 100));
	run_c.set_current_assignment(1, TFeatureLikelihood(5, 30));

	coretools::TNestedVector<TMassSpecRun> runs_per_species;
	runs_per_species.push_back({run_a, run_b});
	runs_per_species.push_back({run_c});
	runs_per_species.push_back();
	return runs_per_species;
}

/// The shape of a random field of the cross-check.
struct TRandomFieldShape {
	size_t species;
	uint32_t molecules;
	size_t filters;
	size_t max_runs_per_species; ///< a species leaf gets 0 .. this many runs
	uint32_t seed;
};

/// A small random field with runs: several filters, several runs per species leaf, species leaves
/// without runs, runs without features, and present cells anywhere, also in species without runs.
struct TRandomField {
	coretools::TNestedVector<TMassSpecRun> runs_per_species;
	std::vector<size_t> species_with_runs;
	std::set<Cell> ones;
	size_t species;
	uint32_t molecules;
	size_t filters;
};

/// Species leaf 0 never gets runs and the last one always does, so every shape that has at least
/// two species leaves covers both.
TRandomField make_random_field(const TRandomFieldShape &shape) {
	std::mt19937 gen(shape.seed);
	const auto draw = [&](size_t n) { return static_cast<size_t>(gen() % n); };

	TRandomField field{{}, {}, {}, shape.species, shape.molecules, shape.filters};
	for (size_t species = 0; species < shape.species; ++species) {
		const bool has_runs = species + 1 == shape.species || (species > 0 && draw(2) == 0);
		std::vector<TMassSpecRun> runs;
		if (has_runs) {
			field.species_with_runs.push_back(species);
			const size_t n_runs = 1 + draw(shape.max_runs_per_species);
			for (size_t r = 0; r < n_runs; ++r) {
				TMassSpecRun run;
				// one run in six has no features at all
				if (draw(6) != 0) {
					const size_t n_features = 1 + draw(4);
					for (size_t f = 0; f < n_features; ++f) {
						std::vector<TFeatureLikelihood> candidates;
						const size_t n_candidates = 1 + draw(3);
						// a feature lists each molecule at most once
						std::set<uint32_t> listed;
						for (size_t c = 0; c < n_candidates; ++c) {
							const auto molecule = static_cast<uint32_t>(draw(shape.molecules));
							if (!listed.insert(molecule).second) { continue; }
							candidates.emplace_back(molecule, static_cast<uint8_t>(20 + draw(200)));
						}
						run.add_likelihood_vector(candidates);
					}
					run.set_probabilities_of_unknowns(
					    std::vector<uint8_t>(run.number_of_features(), 50));
					run.initialize_assignments_to_unknown();
					// a molecule is assigned to at most one feature of a run
					std::set<uint32_t> assigned;
					for (size_t f = 0; f < run.number_of_features(); ++f) {
						// a feature stays unknown or takes one of its candidates
						if (draw(3) == 0) { continue; }
						const auto candidate =
						    run.get_likelihoods_for_feature(f)[draw(run.number_of_candidates(f))];
						if (!assigned.insert(candidate.get_molecule_index()).second) { continue; }
						run.set_current_assignment(f, candidate);
					}
				}
				run.set_filter_index(draw(shape.filters));
				runs.push_back(std::move(run));
			}
		}
		field.runs_per_species.push_back(std::move(runs));
		for (uint32_t m = 0; m < shape.molecules; ++m) {
			if (draw(3) == 0) { field.ones.insert({species, m}); }
		}
	}
	return field;
}

TFieldStorage make_field(const TRandomField &random, const std::set<Cell> &ones) {
	TFieldStorage Y(1000, {random.species, random.molecules});
	for (const auto &[species, molecule] : ones) {
		Y.insert_one(Y.get_linear_index_in_container_space({species, molecule}));
	}
	return Y;
}

/// The shapes of the cross-check: all with at least two filters and a species leaf without runs.
const std::vector<TRandomFieldShape> RANDOM_FIELD_SHAPES = {
    {3, 6, 2, 3, 1},  {4, 8, 2, 4, 2},  {5, 10, 3, 3, 3},  {6, 7, 4, 5, 4},
    {4, 12, 3, 6, 5}, {8, 9, 2, 4, 6},  {5, 5, 5, 3, 7},   {7, 11, 3, 5, 8},
};

} // namespace

TEST(TMassSpecMath_Tests, detected_query_agrees_with_a_scan_after_accepted_moves) {
	coretools::instances::randomGenerator().setSeed(7, true);
	// overlapping candidates, so every move type, swaps included, is reachable
	auto run = make_run(
	    {{TFeatureLikelihood(1, 100), TFeatureLikelihood(2, 120)},
		 {TFeatureLikelihood(1, 90), TFeatureLikelihood(2, 80), TFeatureLikelihood(3, 70)},
		 {TFeatureLikelihood(2, 60), TFeatureLikelihood(3, 50), TFeatureLikelihood(5, 40)}});
	run.set_current_assignment(0, TFeatureLikelihood(1, 100));

	const TAcceptAll scorer;
	size_t updates_with_a_detection = 0;
	for (int update = 0; update < 300; ++update) {
		run.update_all_assignments(scorer, 0.3);
		bool any = false;
		for (uint32_t m = 0; m < NUMBER_OF_MOLECULES; ++m) {
			ASSERT_EQ(run.is_detected(m), detected_by_scan(run, m))
			    << "molecule " << m << " after update " << update;
			any = any || detected_by_scan(run, m);
		}
		updates_with_a_detection += any;
	}
	// the chain must actually have visited states with detections for the check to mean anything
	EXPECT_GT(updates_with_a_detection, 0u);
}

TEST(TMassSpecMath_Tests, detection_term_is_f_or_c_when_detected_and_their_complement_when_not) {
	EXPECT_EQ(mass_spec_math::detection_term(true, true, 0.75, 0.125), 0.75);
	EXPECT_EQ(mass_spec_math::detection_term(true, false, 0.75, 0.125), 0.25);
	EXPECT_EQ(mass_spec_math::detection_term(false, true, 0.75, 0.125), 0.125);
	EXPECT_EQ(mass_spec_math::detection_term(false, false, 0.75, 0.125), 0.875);
}

TEST(TMassSpecMath_Tests, species_without_runs_gets_a_neutral_factor) {
	const auto runs_per_species = make_runs_per_species();
	for (uint32_t m = 0; m < NUMBER_OF_MOLECULES; ++m) {
		const auto factor = mass_spec_math::per_cell_factor(runs_per_species.at(2), m,
		                                                    filter_probability, CONTAMINATION);
		EXPECT_EQ(factor[0], 1.0) << "molecule " << m;
		EXPECT_EQ(factor[1], 1.0) << "molecule " << m;
	}
}

TEST(TMassSpecMath_Tests, per_cell_factor_is_the_change_in_the_whole_log_likelihood) {
	const auto runs_per_species = make_runs_per_species();
	// present cells both detected and not, in runs of both filters, and in the species without
	// runs
	const std::set<Cell> field  = {{0, 1}, {0, 2}, {1, 5}, {1, 7}, {2, 3}};

	for (size_t species = 0; species < NUMBER_OF_SPECIES; ++species) {
		for (uint32_t molecule = 0; molecule < NUMBER_OF_MOLECULES; ++molecule) {
			auto absent  = field;
			auto present = field;
			absent.erase({species, molecule});
			present.insert({species, molecule});
			const double change =
			    mass_spec_math::log_likelihood(runs_per_species, make_field(present),
				                               filter_probability, CONTAMINATION) -
			    mass_spec_math::log_likelihood(runs_per_species, make_field(absent),
				                               filter_probability, CONTAMINATION);

			const auto factor = mass_spec_math::per_cell_factor(
			    runs_per_species.at(species), molecule, filter_probability, CONTAMINATION);
			EXPECT_NEAR(std::log(factor[1]) - std::log(factor[0]), change, 1e-12)
			    << "cell (" << species << ", " << molecule << ")";
		}
	}
}

// A worked example, so that the terms that cancel from every flip above -- the feature terms and
// the bulk of absent, undetected molecules -- are checked too: the contamination move reads them.
TEST(TMassSpecMath_Tests, whole_log_likelihood_of_a_worked_example) {
	auto run = make_run({{TFeatureLikelihood(0, 100)}, {TFeatureLikelihood(1, 120)}});
	run.set_current_assignment(0, TFeatureLikelihood(0, 100)); // feature 1 stays unknown, bin 50
	coretools::TNestedVector<TMassSpecRun> runs_per_species;
	runs_per_species.push_back({run});
	runs_per_species.push_back();
	runs_per_species.push_back();
	const auto flat_filter = [](size_t, uint32_t) { return 0.4; };

	// species 0: molecule 0 detected but absent (contamination), molecule 2 present but not
	// detected (1 - filter), the other six absent and not detected (1 - contamination). Species 1
	// has no runs, so its present cell adds nothing.
	const double expected = std::log(RELATIVE_CALIBRATION_SCORE[100]) +
	                        std::log(RELATIVE_CALIBRATION_SCORE[50]) + std::log(0.1) +
	                        std::log(0.6) + 6.0 * std::log(0.9);
	EXPECT_NEAR(mass_spec_math::log_likelihood(runs_per_species, make_field({{0, 2}, {1, 4}}),
	                                           flat_filter, 0.1),
	            expected, 1e-12);
}

class TRandomFieldCrossCheck : public ::testing::TestWithParam<TRandomFieldShape> {};

TEST_P(TRandomFieldCrossCheck, cell_factor_is_the_change_in_the_whole_log_likelihood) {
	const auto random = make_random_field(GetParam());
	for (size_t species = 0; species < random.species; ++species) {
		for (uint32_t molecule = 0; molecule < random.molecules; ++molecule) {
			auto absent  = random.ones;
			auto present = random.ones;
			absent.erase({species, molecule});
			present.insert({species, molecule});
			const double change =
			    mass_spec_math::log_likelihood(random.runs_per_species, make_field(random, present),
			                                   bounded_filter_probability, CONTAMINATION) -
			    mass_spec_math::log_likelihood(random.runs_per_species, make_field(random, absent),
			                                   bounded_filter_probability, CONTAMINATION);
			const auto factor = mass_spec_math::per_cell_factor(
			    random.runs_per_species.at(species), molecule, bounded_filter_probability, CONTAMINATION);
			EXPECT_NEAR(std::log(factor[1]) - std::log(factor[0]), change, 1e-10)
			    << "cell (" << species << ", " << molecule << ")";
		}
	}
}

TEST_P(TRandomFieldCrossCheck, filter_move_is_the_change_in_the_whole_log_likelihood) {
	const auto random = make_random_field(GetParam());
	const auto Y      = make_field(random, random.ones);
	constexpr double OLD_PROBABILITY = 0.3;
	constexpr double NEW_PROBABILITY = 0.65;
	const mass_spec_math::TLogFilterProbability old_probability{std::log(OLD_PROBABILITY),
	                                                            std::log(1.0 - OLD_PROBABILITY)};
	const mass_spec_math::TLogFilterProbability new_probability{std::log(NEW_PROBABILITY),
	                                                            std::log(1.0 - NEW_PROBABILITY)};
	for (size_t filter = 0; filter < random.filters; ++filter) {
		for (uint32_t molecule = 0; molecule < random.molecules; ++molecule) {
			const auto moved_to = [&](double probability) {
				return [=](size_t f, uint32_t m) {
					return f == filter && m == molecule ? probability
					                                    : bounded_filter_probability(f, m);
				};
			};
			const double change =
			    mass_spec_math::log_likelihood(random.runs_per_species, Y,
			                                   moved_to(NEW_PROBABILITY), CONTAMINATION) -
			    mass_spec_math::log_likelihood(random.runs_per_species, Y,
			                                   moved_to(OLD_PROBABILITY), CONTAMINATION);
			const double ratio = mass_spec_math::filter_move_log_ratio(
			    random.runs_per_species, random.species_with_runs, Y, filter, molecule,
			    old_probability, new_probability);
			EXPECT_NEAR(ratio, change, 1e-10)
			    << "filter " << filter << ", molecule " << molecule;
		}
	}
}

INSTANTIATE_TEST_SUITE_P(RandomFields, TRandomFieldCrossCheck,
                         ::testing::ValuesIn(RANDOM_FIELD_SHAPES));
