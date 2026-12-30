//
// Created for the split of the data sources (LOTUS / simple error model / MS data).
//
#include "TDataModel.h"
#include "Types.h"
#include "acol_commit.h"
#include "cli.h"
#include "coretools/Main/TParameters.h"
#include "coretools/Main/TRandomGenerator.h"
#include <cstddef>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

TDataModel::TDataModel(std::vector<std::unique_ptr<TTree>> &trees, const TDataSources &sources,
                       TMarkovField::TypeParamErrorProbability *omega, size_t n_iterations,
                       const MarkovFieldParams &markov_field_stattools_param,
                       const TParamsMeanLogNu &mean_log_nu, const TParamsVarLogNu &var_log_nu,
                       std::string prefix, bool simulate)
    : _trees(trees), _markov_field(n_iterations, trees, omega, prefix, simulate), _omega(omega),
      _markov_field_stattools_param(markov_field_stattools_param),
#ifdef USE_LOTUS
      _lotus(trees, sources.gamma, sources.error_rate), _gamma(sources.gamma),
      _error_rate(sources.error_rate),
#endif
#ifdef USE_SIMPLE_ERROR_MODEL
      _simple_error_model(trees, sources.epsilon_simple_model),
      _epsilon_simple_model(sources.epsilon_simple_model),
#endif
#ifdef USE_MS_DATA
      _msms_data(trees, _markov_field, sources.mass_spec_filters, sources.contamination_proba),
      _mass_spec_filters(sources.mass_spec_filters),
      _contamination_proba(sources.contamination_proba),
#endif
      _prefix(std::move(prefix)), _simulate(simulate),
      _notifier({ProgramOptions::NTFY_SERVER, ProgramOptions::NTFY_TOPIC,
	             ProgramOptions::RUN_NAME.empty() ? _prefix : ProgramOptions::RUN_NAME,
	             ProgramOptions::RUN_ID}),
      // stattools runs the chain, so this reads the chain length as stattools does.
      _recorder(
          static_cast<size_t>(coretools::instances::parameters().get<double>("iterations", 100000)),
          _prefix + "_diagnostics.tsv"),
      _mean_log_nu(mean_log_nu), _var_log_nu(var_log_nu) {

	// Tell stattools which parameters hang off this box. Only the compiled-in sources contribute.
	std::vector<stattools::TNodeBase *> params;
#ifdef USE_LOTUS
	params.push_back(_gamma);
	params.push_back(_error_rate);
#endif
#ifdef USE_SIMPLE_ERROR_MODEL
	params.push_back(_epsilon_simple_model);
#endif
#ifdef USE_MS_DATA
	params.push_back(_mass_spec_filters);
	params.push_back(_contamination_proba);
#endif
	params.push_back(_omega);
	for (const auto &it : _markov_field_stattools_param) { params.push_back(it.get()); }
	this->addPriorParameter(params);
}

std::string TDataModel::name() const { return "data_model"; }

void TDataModel::initialize() {
#define ACOL_INIT_DATA_SOURCE(member, Type) _##member.initialize(this, _simulate);
	ACOL_DATA_SOURCES(ACOL_INIT_DATA_SOURCE)
#undef ACOL_INIT_DATA_SOURCE

#ifdef USE_MS_DATA
	_msms_data.initialize(this);
#endif

	_omega->initStorage(this, {1});

	for (auto &it : _markov_field_stattools_param) { it->initStorage(this, {0}); }

	if (!_simulate) { _notifier.send(report::started(_run_facts())); }
}

report::TRunFacts TDataModel::_run_facts() const {
	report::TRunFacts run;
	run.name = _notifier.run_name();
	for (const auto &tree : _trees) {
		run.trees.push_back({tree->get_tree_name(), tree->get_number_of_leaves()});
	}
#ifdef USE_LOTUS
	run.data_sources.emplace_back("LOTUS");
#endif
#ifdef USE_SIMPLE_ERROR_MODEL
	run.data_sources.emplace_back("simple error model");
#endif
#ifdef USE_MS_DATA
	run.data_sources.emplace_back("mass spec");
	run.mass_spec =
	    report::TMassSpecFacts{_msms_data.number_of_runs(), _msms_data.number_of_features(),
		                       ProgramOptions::MS_OUTSIDE_RATE, ProgramOptions::MS_UNKNOWN_RATE};
#endif
	const auto chain      = _chain_length();
	run.iterations        = chain.sampling_iterations;
	run.burnin_rounds     = chain.burnin_rounds;
	run.burnin_iterations = chain.burnin_iterations;
	run.threads           = ProgramOptions::NUMBER_OF_THREADS;
	run.seed              = coretools::instances::randomGenerator().getSeed();
	run.commit            = ACOL_COMMIT;
	return run;
}

void TDataModel::guessInitialValues() {
	// Note: stattools only calls this when inferring, never when simulating.
	const auto &Y = _markov_field.get_Y_matrix();
#define ACOL_GUESS_DATA_SOURCE(member, Type) _##member.guess_initial_values(Y);
	ACOL_DATA_SOURCES(ACOL_GUESS_DATA_SOURCE)
#undef ACOL_GUESS_DATA_SOURCE

#ifdef USE_MS_DATA
	_msms_data.guess_initial_values();
#endif

	_omega->set(TypeErrorProbability(ProgramOptions::ERROR_PROBABILITY));
	coretools::instances::logfile().list(
	    "Starting the error probability omega at ", ProgramOptions::ERROR_PROBABILITY,
	    ", under an exponential prior of rate ", ProgramOptions::ERROR_PROBABILITY_PRIOR_RATE,
	    " truncated to (0, 0.5).");

	// Only an inference gets here, and every parameter knows by now whether it is updated.
	_monitor_quantities();
	// The chain starts next.
	_lap_start = std::chrono::steady_clock::now();
}

void TDataModel::_monitor_quantities() {
	const auto &counters = _markov_field.get_link_counters();
	// --Y.update false holds the ones in the field. --Z.update false holds both tree fields.
	_recorder.monitor(
	    "field_ones", diagnostics::TKind::field_count,
	    [&counters] {
		    size_t n = 0;
		    for (size_t bucket = 0; bucket < field_math::TLinkCounters::n_buckets; ++bucket) {
			    n += counters.count(bucket, true);
		    }
		    return static_cast<double>(n);
	    },
	    ProgramOptions::FIX_Y);
	_recorder.monitor(
	    "leaf_pairs_bucket2", diagnostics::TKind::field_count,
	    [&counters] {
		    return static_cast<double>(counters.count(2, false) + counters.count(2, true));
	    },
	    ProgramOptions::FIX_Z);

	_recorder.monitor_parameter(_omega->name(), _omega);
#define ACOL_MONITOR_DATA_SOURCE(member, Type) _##member.monitor(_recorder);
	ACOL_DATA_SOURCES(ACOL_MONITOR_DATA_SOURCE)
#undef ACOL_MONITOR_DATA_SOURCE
#ifdef USE_MS_DATA
	_msms_data.monitor(_recorder);
#endif
	for (const auto &parameter : _mean_log_nu) {
		_recorder.monitor_parameter(parameter->name(), parameter.get());
	}
	for (const auto &parameter : _var_log_nu) {
		_recorder.monitor_parameter(parameter->name(), parameter.get());
	}
}

double TDataModel::getSumLogPriorDensity(const Storage &) const { return data_log_likelihood(); }

double TDataModel::data_log_likelihood() const {
	double sum = 0.0;
#define ACOL_SUM_DATA_SOURCE(member, Type) sum += _##member.log_likelihood();
	ACOL_DATA_SOURCES(ACOL_SUM_DATA_SOURCE)
#undef ACOL_SUM_DATA_SOURCE
#ifdef USE_MS_DATA
	sum += _msms_data.log_likelihood();
#endif
	return sum;
}

void TDataModel::update_markov_field() {
	const size_t iteration = _mrf_update_iteration++;
	_markov_field.update(*this, iteration);
#ifdef USE_MS_DATA
	// Updates the feature<->molecule assignments against the Y this iteration's block update just
	// drew. This update does not change Y. The next block update reads the assignments it leaves.
	// The joint density row of this iteration was written before it, so the row scores Y against
	// the assignments its block update read.
	_msms_data.update_all_MS_assignments();
	// Counted on the iterations the posterior of Y counts, once the assignments have moved.
	_msms_data.count_assignments(iteration);
#endif
	if (const auto *report = _recorder.record()) {
		_end_lap(report->iterations - _reported_sampling_iterations);
		_reported_sampling_iterations = report->iterations;
		_notifier.send(report::routine(_notifier.run_name(), *report, _chain_length(),
		                               _seconds_per_iteration));
		_notifier.send(report::went_silent(_notifier.run_name(), _latest_report_interval));
	}
}

void TDataModel::_end_lap(size_t iterations) {
	const auto now          = std::chrono::steady_clock::now();
	_latest_report_interval = now - _lap_start;
	_lap_start              = now;
	_seconds_per_iteration  = _latest_report_interval.count() / static_cast<double>(iterations);
}

report::TChainLength TDataModel::_chain_length() {
	// stattools has read these three and stored the default of each one not given, so they are
	// the numbers the chain runs. It reads them as doubles, to allow for '1e4'.
	const auto &parameters = coretools::instances::parameters();
	return {static_cast<size_t>(parameters.get<double>("numBurnin")),
	        static_cast<size_t>(parameters.get<double>("burnin")),
	        static_cast<size_t>(parameters.get<double>("iterations"))};
}

TCompiledBlockData TDataModel::begin_block_update() {
	return TCompiledBlockData::begin_with([this]<typename Pass>(std::type_identity<Pass> pass) {
		return _source_of(pass).begin_block_update();
	});
}

void TDataModel::end_block_update(TCompiledBlockData &&data) {
	std::apply(
	    [this]<typename... Passes>(Passes &&...pass) {
		    (_source_of(std::type_identity<std::remove_cvref_t<Passes>>{})
			     .end_block_update(std::forward<Passes>(pass)),
			 ...);
	    },
	    std::move(data).take_passes());
}

#ifdef USE_LOTUS
double TDataModel::calculateLLRatio(TLotus::TypeParamGamma *, size_t /*Index*/) {
	return _lotus.ll_ratio_after_parameter_move();
}

double TDataModel::calculateLLRatio(TLotus::TypeParamErrorRate *, size_t /*Index*/) {
	return _lotus.ll_ratio_after_parameter_move();
}

void TDataModel::updateTempVals(TLotus::TypeParamGamma *, size_t /*Index*/, bool Accepted) {
	if (!Accepted) { _lotus.revert_parameter_move(); }
}

void TDataModel::updateTempVals(TLotus::TypeParamErrorRate *, size_t /*Index*/, bool Accepted) {
	if (!Accepted) { _lotus.revert_parameter_move(); }
}
#endif

#ifdef USE_SIMPLE_ERROR_MODEL
double TDataModel::calculateLLRatio(TSimpleErrorModel::TypeParamEpsilon *, size_t /*Index*/) {
	// O(1): the likelihood depends on the data only through the disagreement count, which does not
	// depend on epsilon. stattools has already proposed, so value() is the proposal.
	return _simple_error_model.log_likelihood_ratio((double)_epsilon_simple_model->oldValue(),
	                                                (double)_epsilon_simple_model->value());
}

void TDataModel::updateTempVals(TSimpleErrorModel::TypeParamEpsilon *, size_t /*Index*/,
                                bool /*Accepted*/) {
	// Nothing to undo: the likelihood is recomputed in O(1) from the disagreement count and the
	// current epsilon, and stattools restores the value itself when a proposal is rejected. The
	// overload still has to exist -- stattools throws at runtime if it is missing.
}
#endif

#ifdef USE_MS_DATA
double TDataModel::calculateLLRatio(TMSMSData::TypeParamMassSpecFilter *, size_t index) {
	return _msms_data.ll_ratio_after_filter_move(index);
}

double TDataModel::calculateLLRatio(TMSMSData::TypeParamContamination *, size_t /*Index*/) {
	return _msms_data.ll_ratio_after_contamination_move();
}

void TDataModel::updateTempVals(TMSMSData::TypeParamMassSpecFilter *, size_t /*Index*/,
                                bool /*Accepted*/) {
	// Nothing to undo: ll_ratio_after_filter_move recomputes from the stored old/new parameter
	// values each time, and stattools restores the value itself when a proposal is rejected.
}

void TDataModel::updateTempVals(TMSMSData::TypeParamContamination *, size_t /*Index*/,
                                bool /*Accepted*/) {
	// Nothing to undo: ll_ratio_after_contamination_move recomputes the whole likelihood at the
	// old and the proposed value each time, and stattools restores the value itself when a
	// proposal is rejected.
}
#endif

double TDataModel::calculateLLRatio(TMarkovField::TypeParamErrorProbability *, size_t /*Index*/) {
	// O(1): the link's likelihood depends on the whole field only through the six counters, and
	// they do not move with the error probability. stattools has already proposed, so the
	// parameter holds the proposal and remembers the value it replaces.
	return _markov_field.link_log_likelihood_ratio();
}

void TDataModel::updateTempVals(TMarkovField::TypeParamErrorProbability *, size_t /*Index*/,
                                bool /*Accepted*/) {
	// Nothing to undo: the link's likelihood is rebuilt in O(1) from the counters and the current
	// error probability, and stattools restores the value itself when a proposal is rejected. The
	// overload still has to exist -- stattools throws at runtime if it is missing.
}

void TDataModel::_simulateUnderPrior(Storage *) {
#ifdef USE_LOTUS
	// Sizes L and sets gamma / epsilon to the values L should be simulated under. Must happen
	// before the field is simulated, because it sizes L.
	_lotus.prepare_for_simulation();
#endif
#ifdef USE_SIMPLE_ERROR_MODEL
	_epsilon_simple_model->set(TypeEpsilonSimpleModel(ProgramOptions::EPSILON_SIMPLE_MODEL));
#endif
	// The field is simulated at the error probability the run was given, not at a draw from the
	// prior, so a simulated data set says which value produced it.
	_omega->set(TypeErrorProbability(ProgramOptions::ERROR_PROBABILITY));

	// first simulate Markov random field
	_markov_field.simulate(*this);

	// then derive each data source from that one simulated Y, and write it out
	const auto &Y = _markov_field.get_Y_matrix();
#define ACOL_SIMULATE_DATA_SOURCE(member, Type)                                                    \
	_##member.simulate_from_Y(Y);                                                                  \
	_##member.write_simulated(_prefix);
	ACOL_DATA_SOURCES(ACOL_SIMULATE_DATA_SOURCE)
#undef ACOL_SIMULATE_DATA_SOURCE
}

void TDataModel::burninHasFinished() {
	_markov_field.burninHasFinished();
#ifdef USE_MS_DATA
	_msms_data.burnin_has_finished();
#endif
	if (const auto *report = _recorder.end_burnin()) {
		_notifier.send(report::burnin_finished(_notifier.run_name(), *report, _chain_length(),
		                                       _seconds_per_iteration));
		_notifier.send(report::went_silent_after_burnin(_notifier.run_name(),
		                                                _latest_report_interval,
		                                                _seconds_per_iteration, _chain_length()));
	}
	// Sampling starts next.
	_lap_start = std::chrono::steady_clock::now();
}

void TDataModel::oneBurninHasFinished() {
	_markov_field.oneBurninHasFinished();
	if (const auto *report = _recorder.end_burnin_round()) {
		_end_lap(report->iterations);
		const auto chain = _chain_length();
		// The last round is reported by the message that the burn-in finished.
		if (report->burnin_round < chain.burnin_rounds) {
			_notifier.send(
			    report::routine(_notifier.run_name(), *report, chain, _seconds_per_iteration));
			_notifier.send(report::went_silent(_notifier.run_name(), _latest_report_interval));
		}
	}
}

void TDataModel::MCMCHasFinished() {
	_markov_field.MCMCHasFinished();
#ifdef USE_MS_DATA
	_msms_data.write_assignment_posterior(_prefix);
#endif
	_final_report = _recorder.finish();
}
