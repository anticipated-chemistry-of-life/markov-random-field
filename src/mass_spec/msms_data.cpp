#include "./msms_data.h"
#include "TMarkovField.h"
#include "Types.h"
#include "cli.h"
#include "constants.h"
#include "coretools/Main/TError.h"
#include "coretools/Main/TLog.h"
#include "mass_spec/filter_grid.h"
#include "mass_spec/mass_spec_file.h"
#include "storages/storage_backend.h"
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

namespace {
/// The leaf names of `tree`, in leaf-index order.
std::vector<std::string> leaf_names(const TTree &tree) {
	const size_t n = tree.get_number_of_leaves();
	std::vector<std::string> names;
	names.reserve(n);
	for (size_t i = 0; i < n; ++i) {
		names.push_back(tree.get_node_id(tree.get_node_index_from_leaf_index(i)));
	}
	return names;
}
} // namespace

void TMSMSData::_load_runs() {
	const auto &filename = ProgramOptions::MS_DATA_FILENAME;
	if (filename.empty()) {
		throw coretools::TUserError("--ms_data is required. This build carries the mass spec data "
		                            "source, so it needs the mass-spec file.");
	}
	auto loaded =
	    mass_spec_file::load(filename, leaf_names(*_species_tree), leaf_names(*_molecules_tree),
		                     ProgramOptions::MS_UNKNOWN_RATE, ProgramOptions::MS_OUTSIDE_RATE);
	_msms_data = std::move(loaded.runs_per_species);
	_filters   = std::move(loaded.filters);
	if (ProgramOptions::WRITE_ASSIGNMENT_POSTERIOR) { _labels = std::move(loaded.labels); }

	_species_has_ms_data.assign(_number_of_species, false);
	_species_with_ms_data.clear();
	size_t n_features = 0;
	std::vector<size_t> runs_per_filter(_filters.size(), 0);
	for (size_t s = 0; s < _number_of_species; ++s) {
		const auto runs         = _msms_data.at(s);
		_species_has_ms_data[s] = !runs.empty();
		if (!runs.empty()) { _species_with_ms_data.push_back(s); }
		for (const auto &run : runs) {
			++runs_per_filter[run.filter_index()];
			n_features += run.number_of_features();
		}
	}
	const size_t n_runs =
	    std::accumulate(runs_per_filter.begin(), runs_per_filter.end(), size_t{0});

	const auto &report = loaded.report;
	auto &log          = coretools::instances::logfile();
	log.startIndent("Read the mass-spec file '", filename, "' (argument 'ms_data'):");
	log.list("Loaded ", n_runs, " runs of ", _species_with_ms_data.size(), " species leaves, with ",
	         n_features, " features. Every assignment starts at the unknown molecule.");
	log.startIndent("Number of filters among the loaded runs: ", _filters.size(),
	                ". Each filter has its own filter probability per molecule leaf. Loaded runs "
	                "per filter:");
	for (size_t filter = 0; filter < _filters.size(); ++filter) {
		log.list("'", _filters[filter], "': ", runs_per_filter[filter]);
	}
	log.endIndent();
	log.list("The unknown rate rho is ", ProgramOptions::MS_UNKNOWN_RATE,
	         " (argument 'ms_unknown_rate'). The outside rate tau is ",
	         ProgramOptions::MS_OUTSIDE_RATE, " (argument 'ms_outside_rate').");
	log.list("A feature's unknown weight is rho times its number of proposed structures, plus tau "
	         "times the likelihood ratios of its outside structures.");
	log.list("The loaded features have ", report.outside_structures,
	         " outside structures. Their likelihood ratios enter the unknown weights, scaled by "
	         "tau.");
	log.list("Skipped ", report.skipped_species, " distinct species that are not species leaves.");
	log.list("Skipped ", report.skipped_molecules,
	         " distinct molecules that are not molecule leaves. In a loaded feature, such a "
	         "structure counts toward the number of proposed structures. Its likelihood ratio "
	         "enters the unknown weight, scaled by tau.");
	log.list("Did not load ", report.features_not_loaded, " features that have no candidate left.");
	log.list("Clamped ", report.clamped_candidates, " candidates and the unknown molecule of ",
	         report.clamped_unknowns,
	         " features whose weight is below the floor of the last bin under their feature's "
	         "largest weight.");
	log.list("SIRIUS keeps at most 200 candidates per feature upstream, so a feature can lack "
	         "its true molecule even when the molecule is a leaf.");
	log.endIndent();
}

void TMSMSData::initialize(TDataModel *box) {
	const auto molecule_names = leaf_names(*_molecules_tree);
	const size_t n            = molecule_names.size();

	_proba_to_pass_filter->initStorage(
	    box, {_filters.size(), n},
	    {std::make_shared<coretools::TNamesStrings>(_filters),
		 std::make_shared<coretools::TNamesStrings>(molecule_names)});

	// scalar — default 1-slot names are correct
	_proba_contamination->initStorage(box, {1});
}

void TMSMSData::guess_initial_values() {
	// every element of every filter
	for (size_t i = 0; i < _proba_to_pass_filter->size(); ++i) {
		_proba_to_pass_filter->set(i, ProgramOptions::INDEX_PROBA_TO_PASS_MS_FILTER);
	}

	_proba_contamination->set(ProgramOptions::PROBA_OF_MS_CONTAMINATION);
}

TMSMSData::TMSMSData(const std::vector<std::unique_ptr<TTree>> &trees,
                     const TMarkovField &markov_field, TypeParamMassSpecFilter *filter_proba,
                     TypeParamContamination *contamination_proba)
    : _markov_field(markov_field) {
	// Must run before initialize() sizes this parameter's storage: stattools's automatic
	// state-posterior tracking for a byte-domain parameter needs max() <= 254 (see constants.h).
	TypeFilterProbability::setMax(MAX_FILTER_PROBABILITY_INDEX);

	for (const auto &tree : trees) {
		if (tree->get_tree_name() == "species") {
			_species_tree = tree.get();
		} else if (tree->get_tree_name() == "molecules") {
			_molecules_tree = tree.get();
		}
	}
	this->_check_trees_exist();
	const size_t number_of_molecules = _molecules_tree->get_number_of_leaves();
	if (number_of_molecules >= MAX_NUMBER_OF_MOLECULES - 1) {
		throw coretools::TUserError("Number of molecules exceeds the maximum allowed (" +
		                            std::to_string(MAX_NUMBER_OF_MOLECULES) + ")");
	}
	_number_of_species = _species_tree->get_number_of_leaves();
	// once the trees are checked we can initialize the MSMS data
	_load_runs();
	_dimensions_for_filters = {_filters.size(), number_of_molecules};
	if (ProgramOptions::WRITE_ASSIGNMENT_POSTERIOR) {
		// the field's own thinning factor, so both posteriors count the same iterations
		_assignment_posterior.initialize(_msms_data,
		                                 markov_field.get_Y_matrix().get_thinning_factor());
	}

	_proba_to_pass_filter = filter_proba;
	_proba_contamination  = contamination_proba;
	// Registering these two with the DAG, and the DAG edge to the Markov field's stattools
	// parameters, is now TDataModel's job: it owns this object's parameters the same way it owns
	// TLotus's and TSimpleErrorModel's (see TDataModel's constructor).
}

double TMSMSData::ll_ratio_after_filter_move(size_t index) const {
	const auto &multidim      = _get_filter_molecule_pair_multidimensional_index_(index);
	const size_t filter_index = multidim[0];
	const size_t molecule_idx = multidim[1];

	const auto new_index = _proba_to_pass_filter->value(index);
	const auto old_index = _proba_to_pass_filter->oldValue(index);
	const auto new_p_pos = filter_grid::log_proba(new_index);
	const auto new_p_neg = filter_grid::log_one_minus_proba(new_index);
	const auto old_p_pos = filter_grid::log_proba(old_index);
	const auto old_p_neg = filter_grid::log_one_minus_proba(old_index);

	// Position 0 should be old, position 1 should be new
	std::array<double, 2> log_lik{};

	// avoid heap allocation by using a local index array
	IndexArray index_in_Y_space    = {0, molecule_idx};
	const TFieldStorage &y_storage = _markov_field.get_Y_matrix();
	for (const size_t species_idx : _species_with_ms_data) {
		index_in_Y_space[0] = species_idx;

		// a missing cell reads as 0, so a direct point lookup covers both cases
		const bool y = y_storage.is_one(index_in_Y_space);
		// filter only enters the likelihood when the molecule is present
		if (!y) { continue; }
		for (const auto &run : get_ms_data_for_species(species_idx)) {
			if (run.filter_index() != filter_index) { continue; } // not this extraction
			const bool ms = run.is_detected(molecule_idx);
			if (ms) {
				log_lik[1] += new_p_pos;
				log_lik[0] += old_p_pos;
			} else {
				log_lik[1] += new_p_neg;
				log_lik[0] += old_p_neg;
			}
		}
	}
	return log_lik[1] - log_lik[0];
}

double TMSMSData::calculate_LL_ratio_for_assignment_move(size_t species_idx,
                                                         const TMassSpecRun &run,
                                                         const TAssignmentProposal &move) const {
	if (!move.is_valid()) {
		throw coretools::TDevError(
		    "Move is invalid and should have been handeled before calling this method");
	}

	// accumulate probabilities (TSumLogProbability::add takes a probability; getSum returns its
	// log).
	coretools::TSumLogProbability p_new{};
	coretools::TSumLogProbability p_old{};

	// --- feature term: the binned weight of the assigned molecule; the unknown
	// molecule's bin lives in the same assignment, so it reads the same way. ---
	p_old.add(mass_spec_math::feature_term(move.old_a));
	p_new.add(mass_spec_math::feature_term(move.new_a));
	if (move.touches_two_features()) {
		p_old.add(mass_spec_math::feature_term(move.old_b));
		p_new.add(mass_spec_math::feature_term(move.new_b));
	}

	// --- filter / contamination term: only real molecules whose "is assigned" status flips matter.
	// Net the real molecules leaving (old assignments) against those arriving (new assignments);
	// any molecule present in both cancels and contributes nothing. Both swap types cancel
	// completely: a plain Swap because each molecule stays assigned, just to the other feature, and
	// a SwapWithUnknown because the molecule that changes hands leaves the other feature and
	// arrives at this one in the same move. ---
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

	const double cont              = (double)_proba_contamination->value();
	const TFieldStorage &y_storage = _markov_field.get_Y_matrix();
	auto y_present                 = [&](uint32_t molecule_idx) {
		return y_storage.is_one(
		    y_storage.get_linear_index_in_Y_space({species_idx, (size_t)molecule_idx}));
	};
	auto filter_prob = [&](uint32_t molecule_idx) {
		return _filter_probability(run.filter_index(), molecule_idx);
	};

	// molecules that were assigned and now are not: ms 1 -> 0
	for (size_t k = 0; k < n_removed; ++k) {
		const uint32_t m = removed[k];
		if (contains(added, n_added, m)) { continue; }
		const bool y      = y_present(m);
		const double filt = filter_prob(m);
		p_old.add(TMassSpecRun::probability_of_assignment(y, true, filt, cont));
		p_new.add(TMassSpecRun::probability_of_assignment(y, false, filt, cont));
	}
	// molecules that were not assigned and now are: ms 0 -> 1
	for (size_t k = 0; k < n_added; ++k) {
		const uint32_t m = added[k];
		if (contains(removed, n_removed, m)) { continue; }
		const bool y        = y_present(m);
		const double filt   = filter_prob(m);
		const double detect = TMassSpecRun::probability_of_assignment(y, true, filt, cont);
		// A present molecule whose filter probability is 0 (index 0, a reachable state) cannot be
		// detected, so the proposed state is impossible. TSumLogProbability takes (0, 1] only.
		if (detect == 0.0) { return -std::numeric_limits<double>::infinity(); }
		p_old.add(TMassSpecRun::probability_of_assignment(y, false, filt, cont));
		p_new.add(detect);
	}

	return p_new.getSum() - p_old.getSum();
}

double TMSMSData::_log_likelihood(double contamination) const {
	return mass_spec_math::log_likelihood(
	    _msms_data, _markov_field.get_Y_matrix(),
	    [this](size_t filter, uint32_t molecule) { return _filter_probability(filter, molecule); },
	    contamination);
}

TMSMSData::TBlockPass TMSMSData::begin_block_update() {
	// The pass lays the probabilities out as the parameter does: filter-major.
	const auto [n_filters, n_molecules] = _dimensions_for_filters;
	_block_filter_probabilities.resize(n_filters * n_molecules);
	for (size_t filter = 0; filter < n_filters; ++filter) {
		for (size_t m = 0; m < n_molecules; ++m) {
			_block_filter_probabilities[_get_linear_index_filter_molecule_pair({filter, m})] =
			    _filter_probability(filter, static_cast<uint32_t>(m));
		}
	}
	return TBlockPass(_msms_data, std::move(_block_filter_probabilities), n_molecules,
	                  static_cast<double>(_proba_contamination->value()));
}

void TMSMSData::end_block_update(TBlockPass &&pass) {
	_block_filter_probabilities = std::move(pass).filter_probabilities();
}

namespace {
/// Supplies `TMassSpecRun` with the part of the assignment likelihood ratio that lives in
/// `TMSMSData`: Y, the mass-spec filter probabilities and the contamination probability. One
/// instance is bound to a single (species, run) pair for the duration of one update.
class TMSMSDataScorer final : public TAssignmentScorer {
private:
	const TMSMSData &_data;
	size_t _species_idx;
	const TMassSpecRun &_run;

public:
	TMSMSDataScorer(const TMSMSData &data, size_t species_idx, const TMassSpecRun &run)
	    : _data(data), _species_idx(species_idx), _run(run) {}

	[[nodiscard]] double log_likelihood_ratio(const TAssignmentProposal &proposal) const override {
		return _data.calculate_LL_ratio_for_assignment_move(_species_idx, _run, proposal);
	}
};
} // namespace

void TMSMSData::update_all_MS_assignments() {
	_check_trees_exist();
	// Each run is swept by exactly one thread and everything the scorer reads (Y, the filter and
	// contamination parameters) is read-only for the duration. Note that the random generator is
	// thread-local, so results are not reproducible across different numbers of threads.
#pragma omp parallel default(none) num_threads(ProgramOptions::NUMBER_OF_THREADS)
	{
		for (size_t i = 0; i < _number_of_species; ++i) {
			if (!_species_has_ms_data.at(i)) continue;
			auto ms_runs = _msms_data.at(i);
#pragma omp for nowait
			for (auto &run : ms_runs) {
				const TMSMSDataScorer scorer(*this, i, run);
				run.update_all_assignments(scorer, ProgramOptions::MS_PROBA_MOVE_TO_UNKNOWN);
			}
		}
	}
}

void TMSMSData::count_assignments(size_t iteration) {
	if (!ProgramOptions::WRITE_ASSIGNMENT_POSTERIOR) { return; }
	_assignment_posterior.add_to_counter(iteration, _msms_data);
}

void TMSMSData::burnin_has_finished() {
	if (!ProgramOptions::WRITE_ASSIGNMENT_POSTERIOR) { return; }
	_assignment_posterior.reset_counts();
}

void TMSMSData::write_assignment_posterior(const std::string &prefix) const {
	if (!ProgramOptions::WRITE_ASSIGNMENT_POSTERIOR) { return; }
	::write_assignment_posterior(prefix + "_assignment_posterior.txt", _assignment_posterior,
	                             _msms_data, _labels, leaf_names(*_species_tree),
	                             leaf_names(*_molecules_tree));
}
