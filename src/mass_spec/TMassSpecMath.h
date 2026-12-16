//
// The likelihood of the mass-spectrometry data source.
//
// A species' runs observe the field through their assignments (CONTEXT.md, "Mass spectrometry").
// A molecule is detected in a run when some feature is assigned to it. Whether it is detected
// depends on whether it is present. Take the field state `y` of the (species, molecule) cell.
// Take the filter probability `f` of (run's filter, molecule) and the contamination probability
// `c`. One run then contributes
//
//     P(detected | y = 1) = f          P(detected | y = 0) = c
//     P(not detected | y = 1) = 1 - f  P(not detected | y = 0) = 1 - c
//
// which is the detection term, `detection_term`. Every run also carries a feature term. It is
// the binned weight of the molecule each feature is assigned to, a likelihood ratio or the unknown
// weight, relative to the feature's largest weight (ADR-0018). It does not read the field.
//
// Conditional on the assignments, the source is therefore per-cell shaped. A cell's factor is the
// product over the species' runs of its detection term. The whole log likelihood is the sum of
// every feature term and every detection term. The two agree exactly. A field draw that reads the
// factor and a parameter move that reads the whole log likelihood therefore score the same model.
//
// Both skip a run without features, see `contributes`. So does the filter-move log ratio, the
// change of the whole log likelihood when one filter probability moves, `filter_move_log_ratio`.
//
// Nothing here is guarded by USE_MS_DATA. It compiles, and is unit-tested, in every build
// configuration. The caller passes the filter probability as a callable
// `(size_t filter, uint32_t molecule) -> double`, so nothing here reads a parameter. The filter
// move takes the old and the new filter probability as `TLogFilterProbability` for the same
// reason. Nothing here knows how the probability is stored or binned.
//

#pragma once

#include "coretools/Containers/TNestedVector.h"
#include "coretools/Containers/TView.h"
#include "coretools/Main/TError.h"
#include "coretools/Math/TSumLog.h"
#include "mass_spec/feature_likelihood.h"
#include "mass_spec/msms_run.h"
#include "storages/storage_concepts.h"
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace mass_spec_math {

/// The feature term of one feature: the weight of the molecule it is assigned to, relative to the
/// feature's largest weight. It reads the assignment's bin. The unknown molecule carries its bin in
/// the same place, so it reads the same way.
[[nodiscard]] inline double feature_term(const TFeatureLikelihood &assignment) {
	return RELATIVE_CALIBRATION_SCORE[assignment.get_binned_likelihood()];
}

/// The detection term: one run's factor for one cell. `present` is the field state of the cell and
/// `detected` is whether the run assigns a feature to the molecule. `filter_probability` is `f` and
/// `contamination` is `c`, the contamination probability. The term is `f` or `1 - f` when the
/// molecule is present, and `c` or `1 - c` when it is absent.
[[nodiscard]] inline double detection_term(bool present, bool detected, double filter_probability,
                                           double contamination) {
	if (present && detected) { return filter_probability; }
	if (present) { return 1.0 - filter_probability; }
	if (detected) { return contamination; }
	return 1.0 - contamination;
}

/// A filter probability `f` as the two logarithms the filter move reads: `log f` and `log(1 - f)`.
struct TLogFilterProbability {
	double log_f;           ///< log f
	double log_one_minus_f; ///< log(1 - f)
};

/// Whether the cell (`species`, `molecule`) of the field is a one. A missing cell reads as 0.
template<BinaryStorage Field>
[[nodiscard]] bool is_present(const Field &Y, size_t species, size_t molecule) {
	return Y.is_one(Y.get_linear_index_in_container_space({species, molecule}));
}

/// The empty-run rule: a run without features contributes no detection term and no feature term.
[[nodiscard]] inline bool contributes(const TMassSpecRun &run) { return !run.empty(); }

/// `{P(runs | Y = 0), P(runs | Y = 1)}` for the cell of `molecule` in a species whose runs are
/// `runs`: the product over the runs of their detection terms. `{1, 1}` for a species without
/// runs, so mass spec changes nothing where there is no data.
template<typename FilterProbability>
[[nodiscard]] std::array<double, 2>
per_cell_factor(coretools::TConstView<TMassSpecRun> runs, uint32_t molecule,
                const FilterProbability &filter_probability, double contamination) {
	std::array<double, 2> factor{1.0, 1.0};
	for (const auto &run : runs) {
		if (!contributes(run)) { continue; }
		const bool detected = run.is_detected(molecule);
		const double pass   = filter_probability(run.filter_index(), molecule);
		factor[0] *= detection_term(false, detected, pass, contamination);
		factor[1] *= detection_term(true, detected, pass, contamination);
	}
	return factor;
}

/// The whole mass-spec log likelihood: every feature term plus, for every run, the detection term
/// of every molecule leaf. `runs_per_species[s]` are the runs of species leaf `s`, and `Y` is laid
/// out `{species leaf, molecule leaf}`.
///
/// The detection term spans the whole molecule space, but almost every molecule is absent and not
/// detected, so that case, `log(1 - contamination)`, is added in bulk; only the present and the
/// detected molecules are scored one by one. The present molecules are read off the field row of
/// each species that carries runs, and no other row is read: few species carry runs, and a walk
/// over every one of the field would visit all the rows that have none. That makes the cost
/// O(species with runs x molecule leaves + features) rather than O(the whole field).
template<BinaryStorage Field, typename FilterProbability>
[[nodiscard]] double log_likelihood(const coretools::TNestedVector<TMassSpecRun> &runs_per_species,
                                    const Field &Y, const FilterProbability &filter_probability,
                                    double contamination) {
	const size_t n_species   = runs_per_species.size();
	const size_t n_molecules = Y.dimensions()[1];
	if (Y.dimensions()[0] != n_species) {
		throw coretools::TDevError("The field has ", Y.dimensions()[0], " species leaves but ",
		                           n_species, " species carry mass-spec runs.");
	}

	const double log_absent_not_detected = std::log(1.0 - contamination);
	coretools::TSumLogProbability sum_log{};
	double bulk_log = 0.0;
	// The present molecules of the species at hand, in ascending order. One buffer serves them all.
	std::vector<uint32_t> present;
	for (size_t species = 0; species < n_species; ++species) {
		const auto runs = runs_per_species.at(species);
		if (runs.empty()) { continue; }
		present.clear();
		for (size_t m = 0; m < n_molecules; ++m) {
			if (is_present(Y, species, m)) {
				present.push_back(static_cast<uint32_t>(m));
			}
		}
		for (const auto &run : runs) {
			if (!contributes(run)) { continue; }
			const size_t filter = run.filter_index();

			// feature terms, and the absent molecules this run detects
			size_t n_scored = 0;
			for (size_t f = 0; f < run.number_of_assignments(); ++f) {
				const auto &assignment = run.get_current_assignment(f);
				sum_log.add(feature_term(assignment));
				if (assignment.is_unknown_molecule()) { continue; }
				const uint32_t m = assignment.get_molecule_index();
				if (is_present(Y, species, m)) { continue; }
				sum_log.add(detection_term(
				    false, true, filter_probability(filter, m), contamination));
				++n_scored;
			}
			// the present molecules, detected or not
			for (const uint32_t m : present) {
				sum_log.add(detection_term(
				    true, run.is_detected(m), filter_probability(filter, m), contamination));
				++n_scored;
			}
			bulk_log += static_cast<double>(n_molecules - n_scored) * log_absent_not_detected;
		}
	}
	return sum_log.getSum() + bulk_log;
}

/// The change of the whole log likelihood when the filter probability of (`filter`, `molecule`)
/// moves from `old_probability` to `new_probability`: `log L(new) - log L(old)`.
///
/// The filter probability enters only where the molecule is present, in every run of this filter.
/// So the answer visits only the species leaves in `species_with_runs` and reads one cell of each.
/// A present cell adds `log f` to the run when the molecule is detected and `log(1 - f)` when not.
/// Both sums are kept apart and subtracted at the end. A run without features is skipped, see
/// `contributes`. No logarithm is computed here.
template<BinaryStorage Field>
[[nodiscard]] double filter_move_log_ratio(const coretools::TNestedVector<TMassSpecRun> &runs_per_species,
                                           std::span<const size_t> species_with_runs, const Field &Y,
                                           size_t filter, uint32_t molecule,
                                           const TLogFilterProbability &old_probability,
                                           const TLogFilterProbability &new_probability) {
	double log_old = 0.0;
	double log_new = 0.0;
	for (const size_t species : species_with_runs) {
		if (!is_present(Y, species, molecule)) { continue; }
		for (const auto &run : runs_per_species.at(species)) {
			if (!contributes(run) || run.filter_index() != filter) { continue; }
			if (run.is_detected(molecule)) {
				log_new += new_probability.log_f;
				log_old += old_probability.log_f;
			} else {
				log_new += new_probability.log_one_minus_f;
				log_old += old_probability.log_one_minus_f;
			}
		}
	}
	return log_new - log_old;
}

/// The change of the whole log likelihood when `run`, a run of species leaf `species`, takes the
/// assignment move `move`: `log L(new) - log L(old)`.
///
/// Two things change. The feature terms of the touched features (one or two) move to their new
/// bins. And a real molecule that leaves the run's assignments, or arrives in them, flips its
/// detected state, which changes its detection term. The molecules that leave are netted against
/// those that arrive. A molecule on both sides cancels. Both swap types cancel completely. In a
/// plain Swap, each molecule stays assigned, just to the other feature. In a SwapWithUnknown, the
/// molecule that changes hands leaves the other feature and arrives at this one in the same move. A run without features contributes nothing, see `contributes`.
/// `filter_probability` is the callable `(filter, molecule) -> f`. Y is read at the cell of
/// (`species`, molecule) only.
template<BinaryStorage Field, typename FilterProbability>
[[nodiscard]] double assignment_move_log_ratio(const TMassSpecRun &run, size_t species, const Field &Y,
                                               const TAssignmentProposal &move,
                                               const FilterProbability &filter_probability,
                                               double contamination) {
	if (!move.is_valid()) {
		throw coretools::TDevError(
		    "Move is invalid and should have been handeled before calling this method");
	}
	if (!contributes(run)) { return 0.0; }

	// accumulate probabilities (TSumLogProbability::add takes a probability; getSum returns its
	// log).
	coretools::TSumLogProbability p_new{};
	coretools::TSumLogProbability p_old{};

	// feature terms: the unknown molecule's bin lives in the same assignment, so it reads the same
	p_old.add(feature_term(move.old_a));
	p_new.add(feature_term(move.new_a));
	if (move.touches_two_features()) {
		p_old.add(feature_term(move.old_b));
		p_new.add(feature_term(move.new_b));
	}

	// detection terms: only real molecules whose "is assigned" status flips matter
	std::array<uint32_t, 2> removed{};
	std::array<uint32_t, 2> added{};
	size_t n_removed = 0;
	size_t n_added   = 0;
	auto push_real   = [](std::array<uint32_t, 2> &out, size_t &n, const TFeatureLikelihood &a) {
		if (!a.is_unknown_molecule()) { out[n++] = a.get_molecule_index(); }
	};
	push_real(removed, n_removed, move.old_a);
	push_real(added, n_added, move.new_a);
	if (move.touches_two_features()) {
		push_real(removed, n_removed, move.old_b);
		push_real(added, n_added, move.new_b);
	}
	auto contains = [](const std::array<uint32_t, 2> &arr, size_t n, uint32_t m) {
		for (size_t k = 0; k < n; ++k) {
			if (arr[k] == m) { return true; }
		}
		return false;
	};
	auto present = [&](uint32_t molecule) {
		return is_present(Y, species, molecule);
	};

	// molecules that were assigned and now are not: detected 1 -> 0
	for (size_t k = 0; k < n_removed; ++k) {
		const uint32_t m = removed[k];
		if (contains(added, n_added, m)) { continue; }
		const bool y      = present(m);
		const double filt = filter_probability(run.filter_index(), m);
		p_old.add(detection_term(y, true, filt, contamination));
		p_new.add(detection_term(y, false, filt, contamination));
	}
	// molecules that were not assigned and now are: detected 0 -> 1
	for (size_t k = 0; k < n_added; ++k) {
		const uint32_t m = added[k];
		if (contains(removed, n_removed, m)) { continue; }
		const bool y      = present(m);
		const double filt = filter_probability(run.filter_index(), m);
		p_old.add(detection_term(y, false, filt, contamination));
		p_new.add(detection_term(y, true, filt, contamination));
	}

	return p_new.getSum() - p_old.getSum();
}

} // namespace mass_spec_math
