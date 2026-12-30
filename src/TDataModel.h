//
// The likelihood box that anchors the model in the stattools DAG.
//
// TDataModel owns the Markov random field (the latent Y and the per-tree Z) and every data source
// that is compiled in. Each per-cell source (LOTUS, the simple error model) is an independent
// likelihood term over the same Y, and satisfies the DataSource concept in
// data_sources/data_source.h; ACOL_DATA_SOURCES(X) there lists whichever are compiled in and
// drives six of this class's per-source sites (initialize, guess_initial_values, the likelihood
// sum, monitored quantities, simulate + write, the accessor pair) from that one list.
//
// Mass spectrometry (USE_MS_DATA, TMSMSData) does not satisfy DataSource. It carries latent state
// of its own, the assignments. So this class wires it by hand. It still takes part in the block
// update through a pass of its own, like every other source (ADR-0017). Its sites are written out
// below, beside the ones ACOL_DATA_SOURCES generates.
//
// Three things per source stay hand-written rather than generated: the member declaration, the
// constructor's forwarding of that source's parameters, and the params-vector push in the
// constructor body below. A source's parameter count varies source to source (LOTUS has two,
// the simple error model one), so those three sites cannot be expressed as one uniform macro row
// without losing that. The parameter-move dispatch (calculateLLRatio / updateTempVals) is
// likewise hand-written per parameter type, because stattools dispatches a move by the
// parameter's own type, not by its owning source.
//
// At least one per-cell source must be compiled in; Types.h enforces that with a static_assert.
//
// This class is deliberately the *only* stattools box in the model. A second box would get its own
// _simulateUnderPrior call, with no ordering guarantee relative to the single Markov field
// simulation that produces Y -- so all sources must derive their simulated data from the same Y
// here. Mass spec being an ordinary member rather than its own box (as it used to be) is what
// keeps this true: it no longer has a _simulateUnderPrior of its own to race against this one.
//

#pragma once

#include "TMarkovField.h"
#include "Types.h"
#include "data_sources/data_source.h"
#include "diagnostics/TRecorder.h"
#include "field/TBlockData.h"
#include "lotus/TLotus.h"
#include "mass_spec/msms_data.h"
#include "ntfy/TNtfyNotifier.h"
#include "simple_error_model/TSimpleErrorModel.h"
#include "stattools/Priors/TBaseLikelihoodPrior.h"
#include "tree/TTree.h"
#include <chrono>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

/// The parameters each compiled-in data source needs. Bundled so that TDataModel's constructor does
/// not have to change shape with the build configuration.
struct TDataSources {
#ifdef USE_LOTUS
	TLotus::TypeParamGamma *gamma          = nullptr;
	TLotus::TypeParamErrorRate *error_rate = nullptr;
#endif
#ifdef USE_SIMPLE_ERROR_MODEL
	TSimpleErrorModel::TypeParamEpsilon *epsilon_simple_model = nullptr;
#endif
#ifdef USE_MS_DATA
	TMSMSData::TypeParamMassSpecFilter *mass_spec_filters  = nullptr;
	TMSMSData::TypeParamContamination *contamination_proba = nullptr;
#endif
};

using TParamsMeanLogNu =
    std::vector<std::unique_ptr<stattools::TParameter<SpecMeanLogNu, PriorOnLogNu>>>;
using TParamsVarLogNu =
    std::vector<std::unique_ptr<stattools::TParameter<SpecVarLogNu, PriorOnLogNu>>>;

class TDataModel : public stattools::prior::TBaseLikelihoodPrior<stattools::TObservationBase,
                                                                 TypeDataObs, NumDimDataObs> {
public:
	// some type aliases, for better readability
	using BoxType = TDataModel;
	using Base    = stattools::prior::TBaseLikelihoodPrior<stattools::TObservationBase, TypeDataObs,
	                                                       NumDimDataObs>;
	using typename Base::Storage;
	using typename Base::UpdatedStorage;

private:
	// trees should be a const ref because we don't want to change the trees and don't want to copy
	// them
	const std::vector<std::unique_ptr<TTree>> &_trees;

	// the latent field: Y and, per tree, Z
	TMarkovField _markov_field;

	// the error probability standing between the two tree fields and the field; owned by TModel,
	// moved by stattools
	TMarkovField::TypeParamErrorProbability *_omega = nullptr;

	// Markov field parameter (only needed for stattools purposes to build a valid DAG)
	const MarkovFieldParams &_markov_field_stattools_param;

	// --- data sources ---
#ifdef USE_LOTUS
	TLotus _lotus;
	TLotus::TypeParamGamma *_gamma          = nullptr;
	TLotus::TypeParamErrorRate *_error_rate = nullptr;
#endif
#ifdef USE_SIMPLE_ERROR_MODEL
	TSimpleErrorModel _simple_error_model;
	TSimpleErrorModel::TypeParamEpsilon *_epsilon_simple_model = nullptr;
#endif
#ifdef USE_MS_DATA
	// Not a DataSource (see the file comment); still an ordinary member TDataModel constructs,
	// initializes and sweeps by hand.
	TMSMSData _msms_data;
	TMSMSData::TypeParamMassSpecFilter *_mass_spec_filters  = nullptr;
	TMSMSData::TypeParamContamination *_contamination_proba = nullptr;
#endif

	// Which data source hands out each pass of TCompiledBlockData. One overload per source that
	// brings a pass of its own to the block update (ADR-0017).
#ifdef USE_LOTUS
	[[nodiscard]] TLotus &_source_of(std::type_identity<TLotus::TBlockPass>) { return _lotus; }
#endif
#ifdef USE_SIMPLE_ERROR_MODEL
	[[nodiscard]] TSimpleErrorModel &_source_of(std::type_identity<TSimpleErrorModel::TBlockPass>) {
		return _simple_error_model;
	}
#endif
#ifdef USE_MS_DATA
	[[nodiscard]] TMSMSData &_source_of(std::type_identity<TMSMSData::TBlockPass>) {
		return _msms_data;
	}
#endif

	// output file
	std::string _prefix;

	// simulate or infer?
	bool _simulate = false;

	// notifications
	TNtfyNotifier _notifier;

	// the monitored quantities of every iteration, and the reports read from them
	diagnostics::TRecorder _recorder;

	// The timing of the reports. It goes in messages only, never in the diagnostics file.
	// A lap runs from one report to the next.
	std::chrono::steady_clock::time_point _lap_start;
	std::chrono::duration<double> _latest_report_interval{0.0};
	double _seconds_per_iteration        = 0.0;
	size_t _reported_sampling_iterations = 0;

	// The report of every sampling iteration, held until the outputs are closed.
	diagnostics::TReport _final_report;

	// the parameters of the prior on log nu, one per tree; here to be monitored
	const TParamsMeanLogNu &_mean_log_nu;
	const TParamsVarLogNu &_var_log_nu;

	// monotonic counter of markov field updates (the update function registered via
	// addFuncToUpdate is no longer passed the iteration number by stattools)
	size_t _mrf_update_iteration = 0;

	void _simulateUnderPrior(Storage *) override;

	/// What the start message reports about this run.
	[[nodiscard]] report::TRunFacts _run_facts() const;

	/// Ends the lap of the latest report, which covered `iterations` new iterations.
	void _end_lap(size_t iterations);

	/// How long the chain is, as stattools runs it.
	[[nodiscard]] static report::TChainLength _chain_length();

	/// Names every monitored quantity of this build to the recorder.
	void _monitor_quantities();

public:
	/// `omega` is the field's own parameter, not a data source's, so it is passed apart from
	/// `sources`: every data source stands above the field, and the error probability stands
	/// inside it.
	TDataModel(std::vector<std::unique_ptr<TTree>> &trees, const TDataSources &sources,
	           TMarkovField::TypeParamErrorProbability *omega, size_t n_iterations,
	           const MarkovFieldParams &markov_field_stattools_param,
	           const TParamsMeanLogNu &mean_log_nu, const TParamsVarLogNu &var_log_nu,
	           std::string prefix, bool simulate);
	~TDataModel() override = default;

	[[nodiscard]] std::string name() const override;
	void initialize() override;
	void guessInitialValues() override;

	void burninHasFinished() override;
	void oneBurninHasFinished() override;
	void MCMCHasFinished() override;

	/// What the finished message needs once the model is gone. It can only be sent then, because
	/// the output files are closed when the model is destroyed.
	struct TFinished {
		TNtfyNotifier notifier;
		diagnostics::TReport report;
	};
	/// Call once, after the chain has run.
	[[nodiscard]] TFinished take_finished() { return {_notifier, std::move(_final_report)}; }

	/// Sum of the log-likelihoods of every compiled-in data source. They are independent terms over
	/// the same Y, so they simply add.
	[[nodiscard]] double getSumLogPriorDensity(const Storage &) const override;

	/// `log p(L, D | Y)`: the same sum, under the name the joint density trace asks for it by. It
	/// is the data factor of the ADR-0005 factorisation, and stattools' own accessor takes a
	/// storage the field has nothing to hand it.
	///
	/// Every compiled-in source, mass spec included. Mass spec enters at its current assignments,
	/// so the joint density stays the whole of the model.
	[[nodiscard]] double data_log_likelihood() const;

	void update_markov_field();

	/// Every compiled-in data source's pass through one block update, folded into one
	/// (field/TBlockData.h). The sources' data and parameters must not move until the fold is
	/// handed back.
	[[nodiscard]] TCompiledBlockData begin_block_update();

	/// Hands each pass back to its data source, which installs what the pass tallied. The fold's
	/// `end_pass` has to have run.
	void end_block_update(TCompiledBlockData &&data);

	// --- MCMC moves, dispatched by stattools on the parameter pointer type ---
	// Each move only recomputes the likelihood of the source that parameter belongs to: the other
	// sources do not depend on it and cancel in the ratio.

#ifdef USE_LOTUS
	[[nodiscard]] double calculateLLRatio(TLotus::TypeParamGamma *, size_t /*Index*/);
	[[nodiscard]] double calculateLLRatio(TLotus::TypeParamErrorRate *, size_t /*Index*/);
	void updateTempVals(TLotus::TypeParamGamma *, size_t /*Index*/, bool Accepted);
	void updateTempVals(TLotus::TypeParamErrorRate *, size_t /*Index*/, bool Accepted);
#endif
#ifdef USE_SIMPLE_ERROR_MODEL
	[[nodiscard]] double calculateLLRatio(TSimpleErrorModel::TypeParamEpsilon *, size_t /*Index*/);
	void updateTempVals(TSimpleErrorModel::TypeParamEpsilon *, size_t /*Index*/, bool Accepted);
#endif
#ifdef USE_MS_DATA
	[[nodiscard]] double calculateLLRatio(TMSMSData::TypeParamMassSpecFilter *, size_t Index);
	[[nodiscard]] double calculateLLRatio(TMSMSData::TypeParamContamination *, size_t /*Index*/);
	void updateTempVals(TMSMSData::TypeParamMassSpecFilter *, size_t /*Index*/, bool Accepted);
	void updateTempVals(TMSMSData::TypeParamContamination *, size_t /*Index*/, bool Accepted);
#endif

	// The error probability is not a data source's parameter, so it is never behind an #ifdef: the
	// link stands between the tree fields and the field in every build.
	[[nodiscard]] double calculateLLRatio(TMarkovField::TypeParamErrorProbability *,
	                                      size_t /*Index*/);
	void updateTempVals(TMarkovField::TypeParamErrorProbability *, size_t /*Index*/, bool Accepted);

	// --- accessors ---

	[[nodiscard]] const TMarkovField &get_markov_field() const { return _markov_field; }
	// Accessor pair generated for every source in ACOL_DATA_SOURCES.
#define ACOL_DATA_SOURCE_ACCESSOR(member, Type)                                                    \
	[[nodiscard]] const Type &get_##member() const { return _##member; }                           \
	[[nodiscard]] Type &get_##member() { return _##member; }
	ACOL_DATA_SOURCES(ACOL_DATA_SOURCE_ACCESSOR)
#undef ACOL_DATA_SOURCE_ACCESSOR
};
