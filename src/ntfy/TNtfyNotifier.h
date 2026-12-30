#pragma once

#include "report.h"
#include <string>
#include <vector>
#define CPPHTTPLIB_OPENSSL_SUPPORT

/// Where the notifications go, and under which name.
struct TNtfySettings {
	/// The address of the ntfy server, as scheme://host[:port].
	std::string server;
	/// Empty: the run sends nothing.
	std::string topic;
	/// Starts every title.
	std::string run_name;
	/// Starts every sequence id, so that two runs on one topic keep separate notifications.
	/// Empty: the notifier draws one.
	std::string run_id;
};

class TNtfyNotifier {
public:
	struct ParamStats {
		double mean;
		double var;
		double sd;
	};

	/// A scalar parameter reported under its own name. Which scalars exist depends on the data
	/// sources compiled in (epsilon comes with LOTUS, epsilon_simple_model with the simple error
	/// model), so they are reported as a named list rather than as fixed arguments.
	struct NamedStats {
		std::string name;
		ParamStats stats;
	};

private:
	TNtfySettings _settings;

	void _send_parameters(std::string_view phase, const std::vector<std::string> &dim_names,
	                      const std::vector<ParamStats> &gamma_stats,
	                      const std::vector<NamedStats> &scalar_stats, int priority,
	                      const std::string &tag) const;

	/// Body shared by the three parameter notifications: one line per tree of gamma,
	/// then one line per scalar. Empty vectors simply produce no lines, which is what a build
	/// without LOTUS (no gamma, no epsilon) reports.
	[[nodiscard]] static std::string
	_format_param_stats(const std::vector<std::string> &dim_names,
	                    const std::vector<ParamStats> &gamma_stats,
	                    const std::vector<NamedStats> &scalar_stats);

public:
	explicit TNtfyNotifier(TNtfySettings settings);

	[[nodiscard]] const std::string &run_name() const { return _settings.run_name; }

	/// Sends `message`, and does nothing without a topic. A send that fails or that the server
	/// rejects is logged as a warning. It is not retried, and it never throws.
	void send(const report::TMessage &message) const;

	void notify_burnin_round(size_t round, size_t total_rounds,
	                         const std::vector<std::string> &dim_names,
	                         const std::vector<ParamStats> &gamma_stats,
	                         const std::vector<NamedStats> &scalar_stats) const;

	void notify_burnin_finished(const std::vector<std::string> &dim_names,
	                            const std::vector<ParamStats> &gamma_stats,
	                            const std::vector<NamedStats> &scalar_stats) const;

	void notify_mcmc_finished(const std::vector<std::string> &dim_names,
	                          const std::vector<ParamStats> &gamma_stats,
	                          const std::vector<NamedStats> &scalar_stats) const;
};
