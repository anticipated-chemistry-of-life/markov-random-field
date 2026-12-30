#pragma once

#include "Types.h"
#include "constants.h"
#include "coretools/Containers/TNestedVector.h"
#include "coretools/Containers/TView.h"
#include "coretools/Main/TError.h"
#include "coretools/algorithms.h"
#include "diagnostics/TRecorder.h"
#include "mass_spec/assignment_posterior.h"
#include "mass_spec/block_pass.h"
#include "mass_spec/filter_grid.h"
#include "mass_spec/msms_run.h"
#include "stattools/ParametersObservations/TParameter.h"
#include "tree/TTree.h"
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

class TMarkovField;
/// Class that stores all the mass spec data: the runs of every species leaf, read from the
/// mass-spec file by `mass_spec_file::load`. A species leaf without runs holds an empty list.
///
/// This class is not a stattools box: its parameters (the filter and contamination
/// probabilities) hang off TDataModel, which owns this object and forwards the MCMC callbacks --
/// the same pattern as TLotus and TSimpleErrorModel (see TDataModel.h).
///
/// Conditional on its assignments, mass spec is per-cell shaped. The block update reads it through
/// the pass this class hands out (`begin_block_update`, mass_spec/block_pass.h). The data
/// log-likelihood reads `log_likelihood`. The class still does not satisfy the DataSource concept
/// (data_sources/data_source.h). It carries latent state of its own, the assignments. They need
/// their own Metropolis update every iteration (update_all_MS_assignments). So TDataModel wires
/// the class by hand, and ACOL_DATA_SOURCES does not name it.
class TMSMSData {
public:
	using TypeParamMassSpecFilter = stattools::TParameter<SpecMassSpecFilter, TDataModel>;
	using TypeParamContamination  = stattools::TParameter<SpecContaminationProba, TDataModel>;

private:
	coretools::TNestedVector<TMassSpecRun> _msms_data;
	TTree *_molecules_tree = nullptr;
	TTree *_species_tree   = nullptr;
	std::array<size_t, 2> _dimensions_for_filters{};
	/// The filter labels of the loaded runs, in filter-index order (`mass_spec_file::TLoaded`).
	std::vector<std::string> _filters;
	size_t _number_of_species;
	const TMarkovField &_markov_field;

	TypeParamContamination *_proba_contamination   = nullptr;
	TypeParamMassSpecFilter *_proba_to_pass_filter = nullptr;

	std::vector<uint8_t> _species_has_ms_data;
	/// The species leaves that carry runs, in ascending order. Few species leaves carry runs. Code
	/// that reads only those species walks this list instead of every species leaf.
	std::vector<size_t> _species_with_ms_data;
	/// The buffer the filter probabilities are read into for a block update. The pass holds it
	/// during the update and hands it back at the end, so that each update refills it in place.
	std::vector<double> _block_filter_probabilities;

	/// What the assignments spent their iterations on. Empty unless `--write_assignment_posterior`.
	TAssignmentPosterior _assignment_posterior;
	/// The names of the runs and features, kept for the posterior's file alone, so empty unless
	/// `--write_assignment_posterior`.
	coretools::TNestedVector<mass_spec_file::TRunLabels> _labels;

	/// Private functions
private:
	/// Reads the runs of every species leaf from `--ms_data` and logs the load report.
	void _load_runs();
	void _check_trees_exist() const {
		if (!_species_tree || !_molecules_tree) {
			throw coretools::TDevError("TMSMSData : missing required tree(s) ");
		}
	}

	[[nodiscard]] size_t _get_linear_index_filter_molecule_pair(
	    const std::array<size_t, 2> &filter_molecule_pair_index) const {
		return coretools::getLinearIndex(filter_molecule_pair_index, _dimensions_for_filters);
	}

	[[nodiscard]] std::array<size_t, 2>
	_get_filter_molecule_pair_multidimensional_index_(size_t filter_molecule_pair_index) const {
		return coretools::getSubscriptsAsArray(filter_molecule_pair_index, _dimensions_for_filters);
	}

	/// The probability that a present molecule passes `filter`, in linear space.
	[[nodiscard]] double _filter_probability(size_t filter, uint32_t molecule) const {
		return filter_grid::proba(_proba_to_pass_filter->value(
		    _get_linear_index_filter_molecule_pair({filter, molecule})));
	}

	/// The whole mass-spec log-likelihood at `contamination`, given the current field, assignments
	/// and filter probabilities (`mass_spec_math::log_likelihood`). The contamination is passed in
	/// rather than read from the parameter, so the old and the proposed value can both be scored.
	[[nodiscard]] double _log_likelihood(double contamination) const;

public:
	explicit TMSMSData(const std::vector<std::unique_ptr<TTree>> &trees,
	                   const TMarkovField &markov_field, TypeParamMassSpecFilter *filter_proba,
	                   TypeParamContamination *contamination_proba);
	~TMSMSData() = default;

	/// Sizes the filter-probability parameter, {filter, molecule leaf}, and the contamination
	/// parameter storage. `box` is the TDataModel the parameters hang off; it has to be passed in
	/// because this class is no longer the box itself.
	void initialize(TDataModel *box);
	void guess_initial_values();

	[[nodiscard]] bool empty() const { return _msms_data.empty(); }

	[[nodiscard]] size_t number_of_runs() const {
		size_t runs = 0;
		for (const size_t s : _species_with_ms_data) { runs += _msms_data.at(s).size(); }
		return runs;
	}

	[[nodiscard]] size_t number_of_features() const {
		size_t features = 0;
		for (const size_t s : _species_with_ms_data) {
			for (const auto &run : _msms_data.at(s)) { features += run.number_of_features(); }
		}
		return features;
	}

	// --- the block update ---

	/// This source's part in one block update (mass_spec/block_pass.h).
	using TBlockPass = mass_spec_math::TBlockPass;

	/// A pass over the runs at the current assignments, filter probabilities and contamination.
	/// None of them moves until the pass is handed back.
	[[nodiscard]] TBlockPass begin_block_update();

	/// Takes back the buffer the pass read the filter probabilities into. The pass tallied
	/// nothing.
	void end_block_update(TBlockPass &&pass);

	/// The whole mass-spec log-likelihood at the current field, assignments and parameters.
	[[nodiscard]] double log_likelihood() const {
		return _log_likelihood((double)_proba_contamination->value());
	}

	[[nodiscard]] coretools::TConstView<TMassSpecRun>
	get_ms_data_for_species(size_t species_idx) const {
		this->_check_trees_exist();
		return _msms_data.at(species_idx);
	};

	[[nodiscard]] coretools::TConstView<TMassSpecRun>
	get_ms_data_for_species(const std::string &species_name) const {
		const size_t species_idx = _species_tree->get_index_within_leaves(species_name);
		return this->get_ms_data_for_species(species_idx);
	};

	[[nodiscard]] coretools::TView<TMassSpecRun> get_ms_data_for_species(size_t species_idx) {
		this->_check_trees_exist();
		return _msms_data.at(species_idx);
	};

	[[nodiscard]] size_t number_of_ms_runs_for_species(size_t species_idx) const {
		this->_check_trees_exist();
		return _msms_data.at(species_idx).size();
	};

	[[nodiscard]] size_t get_molecule_index_within_leaves(const std::string &molecule_name) const {
		this->_check_trees_exist();
		return _molecules_tree->get_index_within_leaves(molecule_name);
	}

	/// Like gamma and the error rate, the contamination probability is a single scalar that enters
	/// (almost) every term of the MS-data likelihood, so we score the whole thing rather than a
	/// localized ratio. The likelihood also depends on Y, the filter probabilities and the
	/// assignments, all of which change in other updates; rather than cache the value and keep it
	/// in sync, we recompute the full likelihood at both the old and the proposed contamination
	/// value here, which is always correct regardless of the order of updates.
	[[nodiscard]] double ll_ratio_after_contamination_move() const {
		return _log_likelihood((double)_proba_contamination->value()) -
		       _log_likelihood((double)_proba_contamination->oldValue());
	}

	[[nodiscard]] double ll_ratio_after_filter_move(size_t index) const;

	/// Log-likelihood ratio (new - old) of a proposed assignment move in a single run. It binds
	/// Y, the filter probabilities and the contamination probability, and calls
	/// `mass_spec_math::assignment_move_log_ratio`. Any proposal/Hastings ratio must be added by
	/// the caller.
	[[nodiscard]] double
	calculate_LL_ratio_for_assignment_move(size_t species_idx, const TMassSpecRun &run,
	                                       const TAssignmentProposal &move) const;

	/// One Metropolis-Hastings update over every feature of every run of every species that has MS
	/// data. See `TMassSpecRun::update_all_assignments`.
	void update_all_MS_assignments();

	/// Counts every feature's current assignment, on the iterations the posterior of Y counts. Does
	/// nothing unless `--write_assignment_posterior`. `iteration` is the field's own, so both
	/// posteriors count the same iterations.
	void count_assignments(size_t iteration);

	/// Forgets what was counted, as the burn-in ends, so that the posterior reports the chain.
	void burnin_has_finished();

	/// Names the contamination probability to the recorder. The filter probabilities are not
	/// monitored.
	void monitor(diagnostics::TRecorder &recorder) const {
		recorder.monitor_parameter(_proba_contamination->name(), _proba_contamination);
	}

	/// Writes `<prefix>_assignment_posterior.txt`, unless `--write_assignment_posterior` is off.
	void write_assignment_posterior(const std::string &prefix) const;
};
