#pragma once

#include "coretools/Main/TError.h"
#include "coretools/Main/TParameters.h"
#include "mass_spec/filter_grid.h"
#include <algorithm>
#include <cctype>
#include <cstddef>
#include <iostream>
#include <string>
#include <string_view>

class ProgramOptions {
public:
	static inline size_t NUMBER_OF_THREADS = 1;

	static inline bool WRITE_Y       = false;
	static inline bool WRITE_Y_TRACE = false;

	static inline bool WRITE_Z       = false;
	static inline bool WRITE_Z_TRACE = false;

	static inline bool WRITE_JOINT_LOG_PROB_DENSITY = false;

	/// Whether to write the posterior of each tree field. It costs one counter per leaf pair per
	/// tree, held for the whole chain, and a pass over the leaf-pair space on every counted
	/// iteration. A run that chose the sparse field chose not to pay that for the field itself, so
	/// it is asked for rather than assumed (ADR-0006).
	static inline bool WRITE_TREE_FIELD_POSTERIORS = false;

	static inline bool WRITE_BRANCH_LENGTHS = false;

	static inline double EPSILON = 0.001;

	static inline size_t BRANCH_LENGTHS_BINS = 50;

	static inline bool FIX_Y = false;

	static inline bool FIX_Z = false;

	static inline std::string LOTUS_FILENAME = "lotus.tsv";

	static inline std::string SIMPLE_DATA_FILENAME = "simple_data.tsv";

	/// Error rate of the simple error model: the probability that a cell of the observed matrix D
	/// reports the opposite of the latent state Y. Used as the simulated truth during simulation
	/// and as the starting value of the inferred epsilon_simple_model parameter during inference.
	static inline double EPSILON_SIMPLE_MODEL = 0.1;

	/// The error probability omega: the rate at which one tree field cell is corrupted before the
	/// two are reconciled into the field (ADR-0005). Used as the simulated truth when simulating
	/// and as the starting value of the inferred omega parameter when inferring.
	static inline double ERROR_PROBABILITY = 0.005;

	/// The rate of the exponential prior on the error probability, truncated to (0, 0.5). A rate of
	/// 20 puts the prior mean at 0.05. A larger rate concentrates the prior harder on small values.
	static inline double ERROR_PROBABILITY_PRIOR_RATE = 200.0;

	static inline double GAMMA = 1.1;

	static inline double ALPHA = 0.5;

	static inline double LOG_NU_C = 0.0;

	/// Standard deviation of the Normal that jitters the per-clique log_nu initial values around
	/// LOG_NU_C. Must be > 0: if every log_nu starts identical, the MLE that seeds var_log_nu is 0,
	/// producing a degenerate (zero-variance) prior that freezes log_nu, mean_log_nu and var_log_nu
	/// (proposals keep being made but are never accepted).
	static inline double LOG_NU_C_INIT_SD = 0.1;

	/// The start index of every filter probability; 127 is p = 0.5. The grid is in
	/// mass_spec/filter_grid.h.
	static inline size_t INITIAL_FILTER_PROBABILITY_INDEX = 127;

	static inline double PROBA_OF_MS_CONTAMINATION = 0.001;

	/// Beta: the probability with which the assignment update proposes to move an already assigned
	/// feature back to the unknown molecule. With probability 1 - beta the update instead picks a
	/// molecule among the candidates of that feature. Must be strictly inside (0, 1): at 0 no
	/// feature ever returns to the unknown molecule (and the reverse move has an infinite Hastings
	/// ratio), at 1 no feature ever moves between two real molecules.
	static inline double MS_PROBA_MOVE_TO_UNKNOWN = 0.1;

	/// The mass-spec file, empty when not given. A build with mass spec requires it.
	static inline std::string MS_DATA_FILENAME;

	/// The unknown rate `rho`: the unknown molecule's weight per structure proposed for a feature.
	/// 1 means "as in the ground truth" of the evidence ratios (ADR-0022). Required with
	/// `--ms_data`, no default. The mass-spec loader checks that it is positive and finite.
	static inline double MS_UNKNOWN_RATE = 0.0;

	/// The outside rate `tau`: the factor on an outside structure's evidence ratio in the unknown
	/// weight of its feature (ADR-0020). Required with `--ms_data`, no default. The mass-spec
	/// loader checks that it is at least 0 and finite.
	static inline double MS_OUTSIDE_RATE = 0.0;

	/// Whether to write `<prefix>_assignment_posterior.txt`: the fraction of counted iterations
	/// each feature spent on each of its candidates and on the unknown molecule. It costs a counter
	/// per candidate of every feature, held for the whole chain, so it is off unless asked for.
	static inline bool WRITE_ASSIGNMENT_POSTERIOR = false;

	static inline std::string_view FIXED_PRIOR_ON_MASS_SPEC_CONTAMINATION_PROBA = "0.3,5.0";

	/// The parameters 'alpha,beta' of the Beta prior on the LOTUS false-record rate epsilon. The
	/// default is uniform on (0, 1). Beta(1, b) has mean 1 / (1 + b).
	static inline std::string EPSILON_PRIOR_PARAMETERS = "1.0,1.0";

	/// The parameters 'shape,rate' of the Gamma prior on the LOTUS detection rate gamma, one for
	/// every tree. The default is an exponential of mean 1. The mean is shape / rate.
	static inline std::string GAMMA_PRIOR_PARAMETERS = "1.0,1.0";

	/// The parameters 'a,b' of the Beta prior on the filter probability, on the grid of
	/// mass_spec/filter_grid.h. The default is U-shaped: it puts the mass towards 0 and 1.
	static inline std::string FILTER_PROBA_PRIOR_PARAMETERS = "0.5,0.5";

	static inline std::string_view FIXED_PRIOR_ON_VAR_LOG_NU = "1.0,2.0";

	static inline size_t NUM_ITERATIONS = 20000;

	/// The ntfy server, and the topic on it. An empty topic sends nothing.
	static inline std::string NTFY_SERVER = "https://ntfy.sh";
	static inline std::string NTFY_TOPIC;

	/// The name that starts every notification title, empty for the output prefix.
	static inline std::string RUN_NAME;

	/// Starts the sequence id of every notification, empty to draw one.
	static inline std::string RUN_ID;

	static void parse() {

		auto &params = coretools::instances::parameters();

		NUMBER_OF_THREADS = coretools::getNumThreads();

		WRITE_Y       = params.exists("write_Y");
		WRITE_Y_TRACE = params.exists("write_Y_trace");

		WRITE_Z       = params.exists("write_Z");
		WRITE_Z_TRACE = params.exists("write_Z_trace");

		WRITE_JOINT_LOG_PROB_DENSITY = params.exists("write_joint_log_prob_density");

		WRITE_TREE_FIELD_POSTERIORS = params.exists("write_tree_field_posteriors");

		WRITE_BRANCH_LENGTHS = params.exists("write_branch_lengths");

		EPSILON = params.get<double>("epsilon", EPSILON);

		BRANCH_LENGTHS_BINS = params.get<size_t>("n_bins", BRANCH_LENGTHS_BINS);

		// --K sized a sheet an older update cached. The block update reads a row at a time, so
		// there is no sheet to size. The old default was larger than any real dimension, so every
		// run that passed K already meant "the whole dimension". A run that still passes it stops
		// here, rather than running to the end and reporting an unused argument.
		if (params.exists("K")) {
			throw coretools::TUserError("--K is gone. The block update reads a whole row of the "
			                            "field at a time, so there is no sheet to size. Remove the "
			                            "argument: the update already covers every leaf.");
		}

		FIX_Y = !params.get("Y.update", true);
		FIX_Z = !params.get("Z.update", true);

		LOTUS_FILENAME = params.get("lotus", LOTUS_FILENAME);

		SIMPLE_DATA_FILENAME = params.get("simple_data", SIMPLE_DATA_FILENAME);

		EPSILON_SIMPLE_MODEL = params.get<double>("epsilon_simple_model", EPSILON_SIMPLE_MODEL);
		// The parameter is ZeroOneOpen; letting an out-of-range value through here would surface as
		// an opaque throw from deep inside stattools instead of a message the user can act on.
		if (EPSILON_SIMPLE_MODEL <= 0.0 || EPSILON_SIMPLE_MODEL >= 1.0) {
			throw coretools::TUserError("--epsilon_simple_model must be strictly between 0 and 1, "
			                            "but got ",
			                            EPSILON_SIMPLE_MODEL, ".");
		}

		ERROR_PROBABILITY = params.get<double>("error_probability", ERROR_PROBABILITY);
		if (ERROR_PROBABILITY <= 0.0 || ERROR_PROBABILITY >= 0.5) {
			// The open interval is a statement about the model, not a range on an argument: at 0
			// the link is the deterministic AND and the block update takes log(0), and at or above
			// 0.5 the tree fields are anti-correlated with the field (ADR-0005).
			throw coretools::TUserError("--error_probability must be strictly between 0 and 0.5, "
			                            "but got ",
			                            ERROR_PROBABILITY, ".");
		}

		ERROR_PROBABILITY_PRIOR_RATE =
		    params.get<double>("error_probability_prior_rate", ERROR_PROBABILITY_PRIOR_RATE);
		if (ERROR_PROBABILITY_PRIOR_RATE <= 0.0) {
			throw coretools::TUserError("--error_probability_prior_rate must be strictly positive, "
			                            "but got ",
			                            ERROR_PROBABILITY_PRIOR_RATE, ".");
		}

		EPSILON_PRIOR_PARAMETERS =
		    params.get<std::string>("epsilon_prior_parameters", EPSILON_PRIOR_PARAMETERS);
		// stattools reads '<name>.priorParameters' into the definition only after a fixed prior
		// has taken its parameters from it, so the prior would silently stay uniform.
		if (params.exists("epsilon.priorParameters")) {
			throw coretools::TUserError("--epsilon.priorParameters does not reach the prior on "
			                            "epsilon. Use --epsilon_prior_parameters instead.");
		}

		GAMMA_PRIOR_PARAMETERS =
		    params.get<std::string>("gamma_prior_parameters", GAMMA_PRIOR_PARAMETERS);
		if (params.exists("gamma.priorParameters")) {
			throw coretools::TUserError("--gamma.priorParameters does not reach the prior on "
			                            "gamma. Use --gamma_prior_parameters instead.");
		}

		FILTER_PROBA_PRIOR_PARAMETERS =
		    params.get<std::string>("filter_proba_prior_parameters", FILTER_PROBA_PRIOR_PARAMETERS);
		// Throws a user error unless both are finite and strictly positive.
		(void)filter_grid::parse_beta_parameters(FILTER_PROBA_PRIOR_PARAMETERS);
		if (params.exists("filter_proba.priorParameters")) {
			throw coretools::TUserError("--filter_proba.priorParameters does not reach the prior "
			                            "on filter_proba. Use --filter_proba_prior_parameters "
			                            "instead.");
		}

		GAMMA = params.get<double>("gamma", GAMMA);

		ALPHA = params.get<double>("alpha", ALPHA);

		LOG_NU_C = params.get<double>("log_nu_c", LOG_NU_C);

		LOG_NU_C_INIT_SD = params.get<double>("log_nu_c_init_sd", LOG_NU_C_INIT_SD);

		// stattools reads '--iterations' as a double, to allow for '1e4', so this does too.
		NUM_ITERATIONS = params.exists("iterations")
		                     ? static_cast<size_t>(params.get<double>("iterations"))
		                     : params.get<size_t>("iterations", NUM_ITERATIONS);

		// Read only when given: a default would be written to '<prefix>.parameters'.
		if (params.exists("ntfy_server")) { NTFY_SERVER = params.get("ntfy_server"); }
		if (params.exists("ntfy_topic")) { NTFY_TOPIC = params.get("ntfy_topic"); }
		if (params.exists("run_name")) { RUN_NAME = params.get("run_name"); }
		if (params.exists("run_id")) {
			RUN_ID              = params.get("run_id");
			// ntfy takes these characters in a sequence id, up to 64 of them. The limit of 48
			// leaves room for the name of the notification after the run id.
			const bool is_valid = !RUN_ID.empty() && RUN_ID.size() <= 48 &&
			                      std::all_of(RUN_ID.begin(), RUN_ID.end(), [](unsigned char c) {
				                      return std::isalnum(c) != 0 || c == '-' || c == '_';
			                      });
			if (!is_valid) {
				throw coretools::TUserError("--run_id must be 1 to 48 letters, digits, '-' or "
				                            "'_', but got '",
				                            RUN_ID, "'.");
			}
		}

		MS_PROBA_MOVE_TO_UNKNOWN =
		    params.get<double>("ms_proba_move_to_unknown", MS_PROBA_MOVE_TO_UNKNOWN);
		if (MS_PROBA_MOVE_TO_UNKNOWN <= 0.0 || MS_PROBA_MOVE_TO_UNKNOWN >= 1.0) {
			throw coretools::TUserError("--ms_proba_move_to_unknown must be strictly between 0 and "
			                            "1, but got ",
			                            MS_PROBA_MOVE_TO_UNKNOWN, ".");
		}

#ifdef USE_MS_DATA
		// Empty when not given. The mass-spec loader requires it, so `--help` still works without.
		MS_DATA_FILENAME = params.get<std::string>("ms_data", "");
		// Required with the file, so `--help` and a missing `--ms_data` are reported on their own.
		if (!MS_DATA_FILENAME.empty()) {
			MS_UNKNOWN_RATE = params.get<double>("ms_unknown_rate");
			MS_OUTSIDE_RATE = params.get<double>("ms_outside_rate");
		}
		WRITE_ASSIGNMENT_POSTERIOR = params.exists("write_assignment_posterior");
#endif
	}

	/// The file the default output prefix is derived from when '--out' is not given. Which data
	/// source that is depends on what was compiled in.
	[[nodiscard]] static std::string default_prefix_source_filename() {
#ifdef USE_LOTUS
		return LOTUS_FILENAME;
#else
		return SIMPLE_DATA_FILENAME;
#endif
	}

	static void printHelp() {
		std::cout << "--numThreads                   Set the number of threads you want to use\n";
		std::cout << "--ntfy_topic                   ntfy topic for the notifications. Without it, "
		             "the run sends none\n";
		std::cout << "--ntfy_server                  ntfy server, as scheme://host[:port]. Default "
		             "https://ntfy.sh\n";
		std::cout << "--run_name                     Name of this run in notification titles. "
		             "Default: the output prefix\n";
		std::cout << "--run_id                       Id that keeps the notifications of two runs "
		             "apart: 1 to 48 letters, digits, '-' or '_'. Default: a new one\n";
		std::cout << "--write_Y                      Write Y output\n";
		std::cout << "--write_Y_trace                Write Y trace\n";
		std::cout << "--write_Z                      Write Z output\n";
		std::cout << "--write_Z_trace                Write Z trace\n";
		std::cout << "--write_branch_lengths         Output branch lengths\n";
		std::cout << "--write_joint_log_prob_density  Trace the joint density, one row per "
		             "thinned iteration. It costs a pass over both node states, so it is off "
		             "unless asked for\n";
		std::cout << "--write_tree_field_posteriors  Write the posterior of each tree field, one "
		             "file per tree. It costs a counter per leaf pair per tree, so it is off "
		             "unless asked for\n";
		std::cout << "--lotus                        LOTUS data file (only with the 'lotus' build "
		             "option)\n";
		std::cout << "--simple_data                  Simple error model data file (only with the "
		             "'simple_data' build option)\n";
		std::cout << "--epsilon_simple_model         Error rate of the simple error model, in "
		             "(0,1). Simulated truth when simulating, starting value when inferring\n";
		std::cout << "--error_probability            Error probability omega, in (0,0.5). "
		             "Simulated truth when simulating, starting value when inferring\n";
		std::cout << "--error_probability_prior_rate Rate of the exponential prior on omega "
		             "(> 0). A rate of 20 puts the prior mean at 0.05\n";
		std::cout << "--epsilon_prior_parameters     Parameters 'alpha,beta' of the Beta prior on "
		             "the LOTUS false-record rate epsilon. Default '1,1', uniform on (0,1). "
		             "Beta(1,b) has mean 1/(1+b)\n";
		std::cout << "--gamma_prior_parameters       Parameters 'shape,rate' of the Gamma prior on "
		             "the LOTUS detection rate gamma. Default '1,1', an exponential of mean 1. "
		             "The mean is shape/rate\n";
		std::cout << "--filter_proba_prior_parameters Parameters 'a,b' of the Beta prior on the "
		             "filter probability (finite, > 0). "
		             "Default '0.5,0.5', U-shaped. Beta(1,1) is uniform\n";
		std::cout << "--ms_proba_move_to_unknown     Probability of proposing to move an assigned "
		             "MS feature back to the unknown molecule (in (0,1))\n";
		std::cout
		    << "--ms_data                      Mass-spec file, tab-separated, with the header "
		       "'species extract run filter feature molecule log_evidence_ratio'. A run is "
		       "keyed by its species and its run id. Each filter of the loaded runs gets its "
		       "own filter probabilities (required in a build with mass spec, letter 'm')\n";
		std::cout << "--ms_unknown_rate              Unknown rate rho of the mass-spec data: the "
		             "unknown molecule's weight per structure proposed for a feature. A feature's "
		             "unknown weight is rho times its number of proposed structures, plus tau "
		             "times the evidence ratios of its outside structures. 1 keeps the odds of "
		             "the ground truth that the evidence ratios were fitted on. Positive and "
		             "finite. Required with --ms_data\n";
		std::cout << "--ms_outside_rate              Outside rate tau of the mass-spec data: the "
		             "factor on the evidence ratio of each outside structure in the unknown "
		             "weight of its feature. An outside structure is a proposed structure that "
		             "is not a molecule leaf. At least 0 and finite. At 0 the unknown weight is "
		             "rho times the number of proposed structures. Required with --ms_data\n";
		std::cout << "--write_assignment_posterior   Write <prefix>_assignment_posterior.txt "
		             "(needs --ms_data): one row per species, run, feature and explanation, "
		             "with the fraction of the counted iterations the feature spent on each of "
		             "its candidate molecules. The fraction spent on the unknown molecule is "
		             "divided: each outside structure gets a row with its share of the unknown "
		             "weight, and the remainder is written under the reserved name '<unlisted>'. "
		             "'<unlisted>' and '<unknown>' cannot be molecule leaves. The "
		             "fractions of a feature sum to 1. Counting uses the burn-in and the "
		             "thinning of the posterior of Y. It costs a counter per candidate of every "
		             "feature, so it is off unless asked for\n";
	}
};
