//
// Reads the mass-spec file into runs (CONTEXT.md, "Mass spectrometry").
//
// The file is tab-separated. Its header is exactly
//
//     species  extract  run  filter  feature  molecule  log_correct_density  log_incorrect_density
//
// and every row names one structure proposed for one feature. A run is a (species leaf, run id)
// pair. Its extract and its filter are labels that every row of the run must repeat. Two runs of
// one extract and one filter stay two runs. A feature is unique within its run, not across runs.
// A filter label is not empty and holds neither whitespace nor `_`. The filters are the distinct
// labels of the loaded runs. The loader indexes them in sorted order of label. The order of the
// rows does not change them. A filter that no loaded run names is not one of them.
//
// A candidate's weight is its likelihood ratio, exp(log correct density - log incorrect density).
// A feature's unknown weight is rho n_f + tau sum LR. Here rho is the unknown rate, and n_f
// counts every proposed structure of the feature, candidate or not. The outside rate is tau. The
// sum runs over the outside structures of the feature: its proposed structures that are not
// molecule leaves. At tau = 0 the unknown weight is rho n_f.
//
// Each weight enters as a bin on a 1/16-nat grid, relative to the largest weight of its feature,
// the unknown weight included. See ADR-0018 and ADR-0020.
//
// No USE_MS_DATA guard covers this file. It compiles, and its tests run, in every build
// configuration.
//

#pragma once

#include "coretools/Containers/TNestedVector.h"
#include "mass_spec/msms_run.h"
#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

namespace mass_spec_file {

/// The name of the unknown molecule. The assignment posterior does not write it: it divides the
/// unknown molecule's fraction into the outside structures and `UNLISTED_MOLECULE_NAME`. The name
/// stays reserved. `<` cannot occur in an InChIKey or a SMILES, and the loader rejects a molecule
/// leaf that carries it, so no molecule leaf can be mistaken for it.
inline constexpr std::string_view UNKNOWN_MOLECULE_NAME = "<unknown>";

/// The name of the row that carries what is left of the unknown molecule's fraction once each
/// outside structure has its share: a structure the list does not hold, or no molecule at all.
/// Reserved like `UNKNOWN_MOLECULE_NAME`.
inline constexpr std::string_view UNLISTED_MOLECULE_NAME = "<unlisted>";

/// What the loader left out, for the log.
struct TLoadReport {
	/// Distinct species that are not species leaves. Their rows are skipped whole.
	size_t skipped_species     = 0;
	/// Distinct molecules that are not molecule leaves, among the rows of kept species.
	size_t skipped_molecules   = 0;
	/// Outside structures in the loaded features, counted by row. Each one's likelihood ratio
	/// enters the unknown weight of its feature, times tau.
	size_t outside_structures  = 0;
	/// Features of kept species with no candidate left.
	size_t features_not_loaded = 0;
	/// Candidates whose bin fell past 255 and was clamped to it.
	size_t clamped_candidates  = 0;
	/// Features whose unknown molecule's bin fell past 255 and was clamped to it.
	size_t clamped_unknowns    = 0;
};

/// What the assignment posterior writer needs of one loaded feature beyond its candidates: its
/// outside structures and the log of rho n_f. The moves never read these.
struct TFeatureOutside {
	/// The molecule name of each outside structure, as the file gave it.
	std::vector<std::string> molecules;
	/// log(tau LR_j) of each outside structure, exact and not binned. -inf at tau = 0.
	std::vector<double> log_weights;
	/// log(rho n_f): the part of the unknown weight that is not an outside structure.
	double log_rho_n_f = 0.0;
};

/// The names the file gave one loaded run and its features, and the weights the posterior writer
/// splits the unknown molecule's fraction by.
struct TRunLabels {
	std::string extract;
	/// The run id, unique within the species.
	std::string run;
	/// One id per loaded feature, in the feature order of the run.
	std::vector<std::string> feature_ids;
	/// The outside structures of each loaded feature, in the same order as `feature_ids`.
	std::vector<TFeatureOutside> outside;
};

struct TLoaded {
	/// The runs of each species leaf, in leaf-index order. Every assignment starts at the unknown
	/// molecule, whose bin is per feature.
	coretools::TNestedVector<TMassSpecRun> runs_per_species;
	/// The labels of `runs_per_species`, run for run.
	coretools::TNestedVector<TRunLabels> labels;
	/// The filter labels of the loaded runs, each once, in index order: sorted. A run's
	/// `filter_index()` indexes this.
	std::vector<std::string> filters;
	TLoadReport report;
};

/// Reads `filename` into runs. `species_leaves` and `molecule_leaves` are the leaf names in
/// leaf-index order. `unknown_rate` is the unknown rate rho and `outside_rate` the outside rate
/// tau.
///
/// Throws TUserError on:
/// - a bad header;
/// - a duplicate (species, run, feature, molecule) row;
/// - a run whose rows disagree on the filter or the extract;
/// - a filter label that is empty or holds whitespace or `_`;
/// - a log density that is not a finite number, a missing one included;
/// - a likelihood ratio whose log is not finite;
/// - a rho that is not positive and finite, or a tau that is negative or not finite;
/// - a molecule leaf named `UNKNOWN_MOLECULE_NAME` or `UNLISTED_MOLECULE_NAME`.
[[nodiscard]] TLoaded load(const std::string &filename,
                           const std::vector<std::string> &species_leaves,
                           const std::vector<std::string> &molecule_leaves, double unknown_rate,
                           double outside_rate);

} // namespace mass_spec_file
