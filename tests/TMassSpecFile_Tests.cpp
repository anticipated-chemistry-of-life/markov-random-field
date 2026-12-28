#include "coretools/Main/TError.h"
#include "mass_spec/mass_spec_file.h"
#include "temp_file.h"
#include "gtest/gtest.h"
#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace {

const std::vector<std::string> SPECIES   = {"Ilex", "Quercus"};
const std::vector<std::string> MOLECULES = {"caffeine", "quercetin", "rutin", "theobromine"};

constexpr uint32_t CAFFEINE    = 0;
constexpr uint32_t QUERCETIN   = 1;
constexpr uint32_t RUTIN       = 2;
constexpr uint32_t THEOBROMINE = 3;

constexpr std::string_view HEADER =
    "species\textract\trun\tfilter\tfeature\tmolecule\tlog_evidence_ratio\n";

/// The extract and the filter of every row that `row` and `ratio_row` write.
const std::string EXTRACT = "e1";
const std::string FILTER  = "positive";

/// One row of the mass-spec file with every column given as text.
std::string full_row(const std::string &species, const std::string &extract, const std::string &run,
                     const std::string &filter, const std::string &feature,
                     const std::string &molecule, const std::string &log_ratio = "1") {
	return species + "\t" + extract + "\t" + run + "\t" + filter + "\t" + feature + "\t" +
	       molecule + "\t" + log_ratio + "\n";
}

/// One row of the mass-spec file, from its log evidence ratio as text.
std::string ratio_row(const std::string &species, const std::string &run,
                      const std::string &feature, const std::string &molecule,
                      const std::string &log_ratio) {
	return full_row(species, EXTRACT, run, FILTER, feature, molecule, log_ratio);
}

/// One row whose evidence ratio is e^`log_ratio`.
std::string row(const std::string &species, const std::string &run, const std::string &feature,
                const std::string &molecule, double log_ratio = 0.0) {
	return ratio_row(species, run, feature, molecule, std::to_string(log_ratio));
}

/// Loads `rows` under the standard header, with the leaves above. The default unknown rate puts
/// the unknown weight of a feature of up to nine rows below 1, so a row of evidence ratio 1
/// takes bin 0. The default outside rate of 0 is ADR-0018: outside structures only count toward
/// n_f.
mass_spec_file::TLoaded load(const std::string &rows, double unknown_rate = 0.1,
                             double outside_rate = 0.0) {
	const TTempFile file("ms.tsv", std::string(HEADER) + rows);
	return mass_spec_file::load(file.path(), SPECIES, MOLECULES, unknown_rate, outside_rate);
}

/// The bin of the unknown molecule in one feature.
uint32_t unknown_bin(const TMassSpecRun &run, size_t feature) {
	return run.get_current_assignment(feature).get_binned_likelihood();
}

/// The candidates of one feature, as molecule leaf -> bin.
std::map<uint32_t, uint32_t> candidates(const TMassSpecRun &run, size_t feature) {
	std::map<uint32_t, uint32_t> bins;
	for (const auto &candidate : run.get_likelihoods_for_feature(feature)) {
		bins[candidate.get_molecule_index()] = candidate.get_binned_likelihood();
	}
	return bins;
}

/// coretools' user error is a CTAD class template, so it cannot be named in an exception
/// declaration and EXPECT_THROW cannot be used on it. Catching the err::TError base and asserting
/// it is *not* a dev error is what "the user gets a clear error" means here. Returns the message,
/// or an empty string when nothing was thrown.
template<typename F> std::string expect_user_error(F &&f, const std::string &context) {
	try {
		f();
	} catch (coretools::err::TError &e) {
		EXPECT_FALSE(e.isDevError())
		    << context << ": expected a user error, got a dev error: " << e.what();
		return e.what();
	}
	ADD_FAILURE() << context << ": expected a user error, got none";
	return "";
}

/// Whether `message` contains `part`.
bool mentions(const std::string &message, const std::string &part) {
	return message.find(part) != std::string::npos;
}

} // namespace

TEST(TMassSpecFile_Tests, an_evidence_ratio_above_1_needs_no_special_case) {
	// ln r: caffeine 2, quercetin 1. n_f = 2 and rho = 1 make the unknown weight 2, ln 2 = 0.693.
	// Bins against the largest weight, caffeine: 0, 16 and round(16 * (2 - 0.693)) = 21.
	const auto loaded = load(ratio_row("Ilex", "r1", "f1", "caffeine", "2") +
	                             ratio_row("Ilex", "r1", "f1", "quercetin", "1"),
	                         1.0);

	ASSERT_EQ(loaded.runs_per_species.size(), SPECIES.size());
	ASSERT_EQ(loaded.runs_per_species.at(0).size(), 1);
	const auto &run = loaded.runs_per_species.at(0)[0];
	ASSERT_EQ(run.number_of_features(), 1);
	EXPECT_EQ(candidates(run, 0), (std::map<uint32_t, uint32_t>{{CAFFEINE, 0}, {QUERCETIN, 16}}));
	EXPECT_EQ(unknown_bin(run, 0), 21);
	EXPECT_TRUE(run.get_current_assignment(0).is_unknown_molecule());
	EXPECT_TRUE(loaded.runs_per_species.at(1).empty());
}

TEST(TMassSpecFile_Tests,
     the_unknown_weight_scales_with_every_row_of_the_feature_in_the_tree_or_not) {
	// rho = 1, so the unknown weight is n_f. f1 has one row: unknown weight 1, a tie with the
	// candidate's ratio of 1. f2 has the candidate and three rows outside the molecule tree:
	// unknown weight 4, so the candidate sits round(16 ln 4) = 22 below it.
	const auto loaded =
	    load(row("Ilex", "r1", "f1", "caffeine") + row("Ilex", "r1", "f2", "caffeine") +
		         row("Ilex", "r1", "f2", "aspirin") + row("Ilex", "r1", "f2", "morphine") +
		         row("Ilex", "r1", "f2", "ibuprofen"),
		     1.0);

	const auto &run = loaded.runs_per_species.at(0)[0];
	ASSERT_EQ(run.number_of_features(), 2);
	EXPECT_EQ(candidates(run, 0), (std::map<uint32_t, uint32_t>{{CAFFEINE, 0}}));
	EXPECT_EQ(unknown_bin(run, 0), 0);
	EXPECT_EQ(candidates(run, 1), (std::map<uint32_t, uint32_t>{{CAFFEINE, 22}}));
}

TEST(TMassSpecFile_Tests, the_unknown_weight_is_the_largest_when_it_exceeds_every_candidate) {
	// rho = 2, n_f = 1: the unknown weight is 2, ln 2 = 0.693. The candidate's ratio is e^-1, so
	// it sits round(16 * (0.693 + 1)) = 27 below it, and the unknown molecule is at bin 0.
	const auto loaded = load(row("Ilex", "r1", "f1", "caffeine", -1.0), 2.0);

	const auto &run = loaded.runs_per_species.at(0)[0];
	EXPECT_EQ(unknown_bin(run, 0), 0);
	EXPECT_EQ(candidates(run, 0), (std::map<uint32_t, uint32_t>{{CAFFEINE, 27}}));
}

TEST(TMassSpecFile_Tests, the_unknown_bin_is_per_feature) {
	// rho = 0.1. f1: the candidate's ratio is 1 and the unknown weight 0.1, so the unknown molecule
	// sits round(16 ln 10) = 37 below. f2: the candidate's ratio is 0.01, so the unknown weight
	// is the largest, at 0, and the candidate sits round(16 ln 10) = 37 below it.
	const auto loaded = load(row("Ilex", "r1", "f1", "caffeine") +
	                         row("Ilex", "r1", "f2", "quercetin", std::log(0.01)));

	const auto &run = loaded.runs_per_species.at(0)[0];
	ASSERT_EQ(run.number_of_features(), 2);
	EXPECT_EQ(unknown_bin(run, 0), 37);
	EXPECT_EQ(unknown_bin(run, 1), 0);
	EXPECT_EQ(candidates(run, 1), (std::map<uint32_t, uint32_t>{{QUERCETIN, 37}}));
}

TEST(TMassSpecFile_Tests, the_unknown_weight_adds_the_outside_rate_times_every_outside_ratio) {
	// rho = 1, tau = 0.5, n_f = 3: the candidate's ratio is 1, and the two outside structures'
	// are 4 and 2. The unknown weight is 1 * 3 + 0.5 * (4 + 2) = 6, so the candidate sits
	// round(16 ln 6) = 29 below it. Without the outside ratios the weight would be 3 and the bin
	// round(16 ln 3) = 18.
	const auto loaded = load(row("Ilex", "r1", "f1", "caffeine") +
	                             row("Ilex", "r1", "f1", "aspirin", std::log(4.0)) +
	                             row("Ilex", "r1", "f1", "morphine", std::log(2.0)),
	                         1.0, 0.5);

	const auto &run = loaded.runs_per_species.at(0)[0];
	EXPECT_EQ(unknown_bin(run, 0), 0);
	EXPECT_EQ(candidates(run, 0), (std::map<uint32_t, uint32_t>{{CAFFEINE, 29}}));
}

TEST(TMassSpecFile_Tests, rho_and_tau_of_1_give_back_the_fitted_scores_of_the_calibration) {
	// The calibration scored caffeine 2, quercetin -1, the outside structure aspirin 0.5 and the
	// unknown molecule 0. With ln 3 = 1.0986123 for the three rows, ln r is the score plus ln 3.
	// Relative to e^2, the unknown molecule holds e^0 + e^0.5 = 2.648721, whose log is 0.974077.
	// So the bins are 0 for caffeine, 16 * 3 = 48 for quercetin and round(16 * 1.025923) = 16 for
	// the unknown molecule: n_f left no trace.
	const auto loaded = load(ratio_row("Ilex", "r1", "f1", "caffeine", "3.0986123") +
	                             ratio_row("Ilex", "r1", "f1", "quercetin", "0.0986123") +
	                             ratio_row("Ilex", "r1", "f1", "aspirin", "1.5986123"),
	                         1.0, 1.0);

	const auto &run = loaded.runs_per_species.at(0)[0];
	EXPECT_EQ(candidates(run, 0), (std::map<uint32_t, uint32_t>{{CAFFEINE, 0}, {QUERCETIN, 48}}));
	EXPECT_EQ(unknown_bin(run, 0), 16);
}

TEST(TMassSpecFile_Tests,
     an_outside_rate_of_zero_gives_the_bins_of_a_file_with_no_outside_structures) {
	// rho = 1 and n_f = 3 in both files, so the unknown weight is 3 and caffeine sits
	// round(16 ln 3) = 18 below it. The first file has two outside structures, one of ratio e^8
	// and one of e^-3. The second has no outside structure: its two other structures are molecule
	// leaves of ratio e^-20, far below the unknown weight, so they move neither the largest weight
	// nor the bin of caffeine.
	const auto with_outside =
	    load(row("Ilex", "r1", "f1", "caffeine") + row("Ilex", "r1", "f1", "aspirin", 8.0) +
		         row("Ilex", "r1", "f1", "morphine", -3.0),
		     1.0, 0.0);
	const auto without_outside =
	    load(row("Ilex", "r1", "f1", "caffeine") + row("Ilex", "r1", "f1", "quercetin", -20.0) +
		         row("Ilex", "r1", "f1", "rutin", -20.0),
		     1.0, 0.0);

	for (const auto *loaded : {&with_outside, &without_outside}) {
		const auto &run = loaded->runs_per_species.at(0)[0];
		EXPECT_EQ(unknown_bin(run, 0), 0);
		EXPECT_EQ(candidates(run, 0).at(CAFFEINE), 18);
	}
}

TEST(TMassSpecFile_Tests, a_dominant_outside_match_gives_the_unknown_molecule_bin_0) {
	// rho = 0.1, tau = 1, n_f = 2: the unknown weight is 0.2 + e^10, so ln of it is 10 to within
	// 1e-5, and the candidate of ratio 1 sits round(16 * 10) = 160 below it.
	const auto loaded = load(
	    row("Ilex", "r1", "f1", "caffeine") + row("Ilex", "r1", "f1", "aspirin", 10.0), 0.1, 1.0);

	const auto &run = loaded.runs_per_species.at(0)[0];
	EXPECT_EQ(unknown_bin(run, 0), 0);
	EXPECT_EQ(candidates(run, 0), (std::map<uint32_t, uint32_t>{{CAFFEINE, 160}}));
}

TEST(TMassSpecFile_Tests, an_outside_ratio_too_large_for_a_double_does_not_overflow_the_weight) {
	// e^800 is infinite as a double. On the log scale it is an ordinary number: the unknown
	// molecule takes bin 0 and the candidate falls past the floor.
	const auto loaded = load(
	    row("Ilex", "r1", "f1", "caffeine") + row("Ilex", "r1", "f1", "aspirin", 800.0), 0.1, 1.0);

	const auto &run = loaded.runs_per_species.at(0)[0];
	EXPECT_EQ(unknown_bin(run, 0), 0);
	EXPECT_EQ(candidates(run, 0), (std::map<uint32_t, uint32_t>{{CAFFEINE, 255}}));
	EXPECT_EQ(loaded.report.clamped_candidates, 1);
	EXPECT_EQ(loaded.report.clamped_unknowns, 0);
}

TEST(TMassSpecFile_Tests, the_report_counts_the_outside_structures_of_loaded_features_only) {
	// Ilex f1 has two outside structures and Quercus f1 one. Ilex f2 has no candidate, so it is not
	// loaded and its outside structure enters no weight. Zea is not a species leaf.
	const auto loaded =
	    load(row("Ilex", "r1", "f1", "caffeine") + row("Ilex", "r1", "f1", "aspirin") +
		         row("Ilex", "r1", "f1", "morphine") + row("Ilex", "r1", "f2", "aspirin") +
		         row("Quercus", "r1", "f1", "rutin") + row("Quercus", "r1", "f1", "ibuprofen") +
		         row("Zea", "r1", "f1", "caffeine") + row("Zea", "r1", "f1", "aspirin"),
		     0.1, 0.5);

	EXPECT_EQ(loaded.report.outside_structures, 3);
}

TEST(TMassSpecFile_Tests, a_weight_below_the_floor_takes_bin_255_and_counts_as_clamped) {
	// rho n_f = 1 for four rows, so the unknown weight ties the best candidate at ln 0. The floor
	// is 255/16 = 15.94 nats below it: ln r -20 and -30 are far below, -15.9 (bin 254) just above.
	const auto loaded = load(
	    row("Ilex", "r1", "f1", "caffeine") + row("Ilex", "r1", "f1", "quercetin", -20.0) +
	        row("Ilex", "r1", "f1", "rutin", -15.9) + row("Ilex", "r1", "f1", "theobromine", -30.0),
	    0.25);

	const auto &run = loaded.runs_per_species.at(0)[0];
	EXPECT_EQ(candidates(run, 0),
	          (std::map<uint32_t, uint32_t>{
	              {CAFFEINE, 0}, {QUERCETIN, 255}, {RUTIN, 254}, {THEOBROMINE, 255}}));
	EXPECT_EQ(unknown_bin(run, 0), 0);
	EXPECT_EQ(loaded.report.clamped_candidates, 2);
}

TEST(TMassSpecFile_Tests, an_unknown_weight_below_the_floor_takes_bin_255_and_counts_as_clamped) {
	// rho = 1e-9, n_f = 1: ln of the unknown weight is -20.7. f1's candidate has ratio 1, so the
	// unknown weight is 20.7 nats below it, past the floor. f2's candidate has ratio e^-19, so the
	// unknown weight is round(16 * 1.7) = 28 below it, inside the grid.
	const auto loaded = load(
	    row("Ilex", "r1", "f1", "caffeine") + row("Ilex", "r1", "f2", "quercetin", -19.0), 1e-9);

	const auto &run = loaded.runs_per_species.at(0)[0];
	EXPECT_EQ(unknown_bin(run, 0), 255);
	EXPECT_EQ(unknown_bin(run, 1), 28);
	EXPECT_EQ(loaded.report.clamped_unknowns, 1);
	EXPECT_EQ(loaded.report.clamped_candidates, 0);
}

TEST(TMassSpecFile_Tests, a_gap_between_two_weights_as_wide_as_a_double_allows_still_clamps) {
	// ln r of caffeine is 1e308 and of quercetin -1e308. Each is finite, their gap is 2e308.
	const auto loaded = load(ratio_row("Ilex", "r1", "f1", "caffeine", "1e308") +
	                         ratio_row("Ilex", "r1", "f1", "quercetin", "-1e308"));

	const auto &run = loaded.runs_per_species.at(0)[0];
	EXPECT_EQ(candidates(run, 0), (std::map<uint32_t, uint32_t>{{CAFFEINE, 0}, {QUERCETIN, 255}}));
	EXPECT_EQ(unknown_bin(run, 0), 255);
}

TEST(TMassSpecFile_Tests, skipped_species_and_molecules_count_once_however_many_rows_name_them) {
	const auto loaded =
	    load(row("Pinus", "r1", "f1", "caffeine") + row("Pinus", "r2", "f1", "caffeine") +
		     row("Abies", "r1", "f1", "caffeine") + row("Ilex", "r1", "f1", "caffeine") +
		     row("Ilex", "r1", "f1", "aspirin") + row("Ilex", "r1", "f2", "aspirin") +
		     row("Ilex", "r1", "f2", "quercetin") + row("Quercus", "r1", "f1", "aspirin") +
		     row("Quercus", "r1", "f1", "morphine") + row("Quercus", "r1", "f1", "rutin"));

	EXPECT_EQ(loaded.report.skipped_species, 2);
	EXPECT_EQ(loaded.report.skipped_molecules, 2);
	EXPECT_EQ(loaded.report.features_not_loaded, 0);
	const auto &ilex = loaded.runs_per_species.at(0)[0];
	EXPECT_EQ(candidates(ilex, 0), (std::map<uint32_t, uint32_t>{{CAFFEINE, 0}}));
	EXPECT_EQ(candidates(ilex, 1), (std::map<uint32_t, uint32_t>{{QUERCETIN, 0}}));
}

TEST(TMassSpecFile_Tests, a_feature_with_only_skipped_candidates_is_not_loaded_and_is_counted) {
	const auto loaded =
	    load(row("Ilex", "r1", "f1", "aspirin") + row("Ilex", "r1", "f1", "morphine") +
		     row("Ilex", "r1", "f2", "caffeine") + row("Quercus", "r1", "f1", "aspirin"));

	EXPECT_EQ(loaded.report.features_not_loaded, 2);
	const auto &ilex = loaded.runs_per_species.at(0);
	ASSERT_EQ(ilex.size(), 1);
	ASSERT_EQ(ilex[0].number_of_features(), 1);
	EXPECT_EQ(candidates(ilex[0], 0), (std::map<uint32_t, uint32_t>{{CAFFEINE, 0}}));
}

TEST(TMassSpecFile_Tests,
     two_runs_of_one_extract_and_one_filter_are_two_runs_and_a_feature_id_is_one_per_run) {
	// Every Ilex row names the extract e1 and the filter positive, so r1 and r2 differ only in
	// their run id. Both list f1, and both list caffeine for it. Quercus reuses the run id r1 for
	// another extract.
	const auto loaded =
	    load(row("Ilex", "r1", "f1", "caffeine") +
		     full_row("Quercus", "e9", "r1", FILTER, "f1", "rutin") +
		     row("Ilex", "r2", "f1", "theobromine") + row("Ilex", "r1", "f1", "quercetin") +
		     row("Ilex", "r2", "f1", "caffeine"));

	const auto &ilex = loaded.runs_per_species.at(0);
	ASSERT_EQ(ilex.size(), 2);
	ASSERT_EQ(ilex[0].number_of_features(), 1);
	ASSERT_EQ(ilex[1].number_of_features(), 1);
	EXPECT_EQ(candidates(ilex[0], 0),
	          (std::map<uint32_t, uint32_t>{{CAFFEINE, 0}, {QUERCETIN, 0}}));
	EXPECT_EQ(candidates(ilex[1], 0),
	          (std::map<uint32_t, uint32_t>{{CAFFEINE, 0}, {THEOBROMINE, 0}}));

	const auto &quercus = loaded.runs_per_species.at(1);
	ASSERT_EQ(quercus.size(), 1);
	EXPECT_EQ(candidates(quercus[0], 0), (std::map<uint32_t, uint32_t>{{RUTIN, 0}}));
}

TEST(TMassSpecFile_Tests,
     every_loaded_run_and_feature_is_labelled_with_the_names_the_file_gave_it) {
	// f2 of Ilex/r1 has no candidate left, so it is not loaded and not labelled. The labels of
	// the loaded features keep the order of the features inside the run.
	const auto loaded = load(row("Ilex", "r1", "f9", "caffeine") +
	                         row("Ilex", "r1", "f2", "aspirin") + row("Ilex", "r1", "f1", "rutin") +
	                         full_row("Ilex", "e2", "r2", FILTER, "f1", "theobromine") +
	                         row("Quercus", "r1", "f1", "rutin"));

	const auto &ilex = loaded.labels.at(0);
	ASSERT_EQ(ilex.size(), 2);
	EXPECT_EQ(ilex[0].extract, "e1");
	EXPECT_EQ(ilex[0].run, "r1");
	EXPECT_EQ(ilex[0].feature_ids, (std::vector<std::string>{"f9", "f1"}));
	EXPECT_EQ(ilex[1].extract, "e2");
	EXPECT_EQ(ilex[1].run, "r2");
	EXPECT_EQ(ilex[1].feature_ids, (std::vector<std::string>{"f1"}));

	const auto &quercus = loaded.labels.at(1);
	ASSERT_EQ(quercus.size(), 1);
	EXPECT_EQ(quercus[0].extract, "e1");
	EXPECT_EQ(quercus[0].run, "r1");

	// one label per run, one feature id per feature, in the order of the runs
	ASSERT_EQ(loaded.runs_per_species.at(0).size(), 2);
	EXPECT_EQ(loaded.runs_per_species.at(0)[0].number_of_features(), 2);
}

TEST(TMassSpecFile_Tests, a_run_whose_rows_disagree_on_filter_or_extract_is_an_error) {
	// The bad row is line 4 of the file, the header being line 1. Its run r7 started on line 2.
	for (const std::string &bad : {full_row("Ilex", EXTRACT, "r7", "negative", "f2", "rutin"),
	                               full_row("Ilex", "e2", "r7", FILTER, "f2", "rutin")}) {
		const auto message = expect_user_error(
		    [&] {
			    (void)load(row("Ilex", "r7", "f1", "caffeine") +
				           row("Quercus", "r1", "f1", "rutin") + bad);
		    },
		    "row " + bad);
		EXPECT_TRUE(mentions(message, "Line 4")) << message;
		EXPECT_TRUE(mentions(message, "'r7'")) << message;
	}
	// a run of a species that is no leaf is checked too
	expect_user_error(
	    [&] {
		    (void)load(row("Ilex", "r1", "f1", "caffeine") + row("Pinus", "r1", "f1", "caffeine") +
			           full_row("Pinus", "e2", "r1", FILTER, "f2", "caffeine"));
	    },
	    "a skipped species");
}

TEST(TMassSpecFile_Tests,
     a_filter_label_that_is_empty_or_holds_whitespace_or_an_underscore_is_an_error) {
	for (const std::string filter :
	     {"", " ", "pos itive", "positive ", "pos\vitive", "pos_itive", "_"}) {
		const auto message = expect_user_error(
		    [&] { (void)load(full_row("Ilex", EXTRACT, "r1", filter, "f1", "caffeine")); },
		    "filter '" + filter + "'");
		EXPECT_TRUE(mentions(message, "filter label '" + filter + "'")) << message;
		EXPECT_TRUE(mentions(message, "Line 2")) << message;
		EXPECT_TRUE(mentions(message, "run 'r1'")) << message;
	}
	const auto loaded = load(full_row("Ilex", EXTRACT, "r1", "positive-MeOH", "f1", "caffeine"));
	EXPECT_EQ(loaded.runs_per_species.at(0).size(), 1);
}

TEST(TMassSpecFile_Tests, filters_are_indexed_in_sorted_label_order_whatever_the_row_order) {
	const std::string ilex_negative = full_row("Ilex", EXTRACT, "r1", "negative", "f1", "caffeine");
	const std::string ilex_positive = full_row("Ilex", EXTRACT, "r2", "positive", "f1", "rutin");
	const std::string quercus_blank = full_row("Quercus", EXTRACT, "r1", "blank", "f1", "rutin");
	for (const auto &rows : {ilex_positive + quercus_blank + ilex_negative,
	                         ilex_negative + ilex_positive + quercus_blank,
	                         quercus_blank + ilex_positive + ilex_negative}) {
		const auto loaded = load(rows);

		EXPECT_EQ(loaded.filters, (std::vector<std::string>{"blank", "negative", "positive"}));
		std::map<std::string, size_t> filter_of_run;
		for (size_t species = 0; species < SPECIES.size(); ++species) {
			const auto runs   = loaded.runs_per_species.at(species);
			const auto labels = loaded.labels.at(species);
			for (size_t r = 0; r < runs.size(); ++r) {
				filter_of_run[SPECIES[species] + "/" + labels[r].run] = runs[r].filter_index();
			}
		}
		EXPECT_EQ(filter_of_run, (std::map<std::string, size_t>{
		                             {"Ilex/r1", 1}, {"Ilex/r2", 2}, {"Quercus/r1", 0}}));
	}
}

TEST(TMassSpecFile_Tests, a_filter_only_on_runs_that_are_not_loaded_is_not_counted) {
	// Pinus is no species leaf. Ilex/r2 lists only aspirin, so it has no feature left. Neither
	// counts. Positive is filter 0, though "blank" and "negative" sort before it.
	const auto loaded = load(full_row("Pinus", EXTRACT, "r1", "blank", "f1", "caffeine") +
	                         full_row("Ilex", EXTRACT, "r2", "negative", "f1", "aspirin") +
	                         row("Ilex", "r1", "f1", "caffeine"));

	EXPECT_EQ(loaded.filters, (std::vector<std::string>{"positive"}));
	ASSERT_EQ(loaded.runs_per_species.at(0).size(), 1);
	EXPECT_EQ(loaded.runs_per_species.at(0)[0].filter_index(), 0);
}

TEST(TMassSpecFile_Tests, a_molecule_leaf_named_like_the_unlisted_row_is_an_error) {
	const TTempFile file("ms.tsv", std::string(HEADER) + row("Ilex", "r1", "f1", "caffeine"));
	expect_user_error(
	    [&] {
		    (void)mass_spec_file::load(
		        file.path(), SPECIES,
		        {"caffeine", std::string(mass_spec_file::UNLISTED_MOLECULE_NAME)}, 0.1, 0.0);
	    },
	    "a molecule leaf named like the unlisted row");
}

TEST(TMassSpecFile_Tests, a_molecule_leaf_named_like_the_unknown_molecule_is_an_error) {
	const TTempFile file("ms.tsv", std::string(HEADER) + row("Ilex", "r1", "f1", "caffeine"));
	expect_user_error(
	    [&] {
		    (void)mass_spec_file::load(
		        file.path(), SPECIES,
		        {"caffeine", std::string(mass_spec_file::UNKNOWN_MOLECULE_NAME)}, 0.1, 0.0);
	    },
	    "a molecule leaf named like the unknown molecule");
}

TEST(TMassSpecFile_Tests, a_header_other_than_the_seven_columns_in_order_is_an_error) {
	const std::string start = "species\textract\trun\tfilter\tfeature\tmolecule\t";
	const std::string cells = "Ilex\te1\tr1\tpositive\tf1\tcaffeine\t";
	for (const auto &[header, body] : std::vector<std::pair<std::string, std::string>>{
	         // the former format, whose two densities gave a likelihood ratio
	         {start + "log_correct_density\tlog_incorrect_density\n", cells + "-1\t-2\n"},
	         {start + "log_likelihood_ratio\n", cells + "1\n"},
	         {start + "log_evidence_ratio\tx\n", cells + "1\t1\n"},
	         {"species\textract\tfilter\trun\tfeature\tmolecule\tlog_evidence_ratio\n",
			  "Ilex\te1\tpositive\tr1\tf1\tcaffeine\t1\n"},
	         {"species\textract\trun\tfeature\tmolecule\tlog_evidence_ratio\n",
			  "Ilex\te1\tr1\tf1\tcaffeine\t1\n"}}) {
		const TTempFile file("ms.tsv", header + body);
		const auto message = expect_user_error(
		    [&] { (void)mass_spec_file::load(file.path(), SPECIES, MOLECULES, 0.1, 0.0); },
		    "header " + header);
		EXPECT_TRUE(
		    mentions(message, "'species extract run filter feature molecule log_evidence_ratio'"))
		    << message;
	}
}

TEST(TMassSpecFile_Tests, a_duplicate_row_is_an_error_even_where_it_would_be_skipped) {
	for (const std::string &duplicated :
	     {row("Ilex", "r1", "f1", "caffeine"), row("Ilex", "r1", "f1", "aspirin"),
	      row("Pinus", "r1", "f1", "caffeine")}) {
		expect_user_error(
		    [&] { (void)load(duplicated + row("Ilex", "r1", "f1", "rutin") + duplicated); },
		    "row " + duplicated);
	}
}

TEST(TMassSpecFile_Tests, a_log_evidence_ratio_that_is_not_a_finite_number_is_an_error) {
	for (const std::string value : {"nan", "inf", "-inf", "1e999", "abc", "1x", ""}) {
		const auto message = expect_user_error(
		    [&] {
			    (void)load(row("Ilex", "r1", "f1", "caffeine") +
				           ratio_row("Ilex", "r1", "f1", "rutin", value));
		    },
		    "log_evidence_ratio '" + value + "'");
		EXPECT_TRUE(mentions(message, "Line 3")) << message;
		EXPECT_TRUE(mentions(message, "log_evidence_ratio '" + value + "'")) << message;
	}
}

TEST(TMassSpecFile_Tests, a_log_evidence_ratio_on_a_skipped_row_must_still_be_a_finite_number) {
	for (const std::string &bad : {ratio_row("Ilex", "r1", "f1", "aspirin", "nan"),
	                               ratio_row("Pinus", "r1", "f1", "caffeine", "inf")}) {
		expect_user_error([&] { (void)load(row("Ilex", "r1", "f1", "caffeine") + bad); },
		                  "row " + bad);
	}
}

TEST(TMassSpecFile_Tests, an_unknown_rate_that_is_not_positive_and_finite_is_an_error) {
	for (const double unknown_rate : {0.0, -0.1, std::nan(""), HUGE_VAL, -HUGE_VAL}) {
		expect_user_error([&] { (void)load(row("Ilex", "r1", "f1", "caffeine"), unknown_rate); },
		                  "rho = " + std::to_string(unknown_rate));
	}
}

TEST(TMassSpecFile_Tests, an_outside_rate_that_is_negative_or_not_finite_is_an_error) {
	for (const double outside_rate : {-0.1, -HUGE_VAL, HUGE_VAL, std::nan("")}) {
		expect_user_error(
		    [&] { (void)load(row("Ilex", "r1", "f1", "caffeine"), 0.1, outside_rate); },
		    "tau = " + std::to_string(outside_rate));
	}
}
