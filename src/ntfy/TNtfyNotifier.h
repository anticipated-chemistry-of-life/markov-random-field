#pragma once

#include "diagnostics/TRecorder.h"
#include <string>
#include <vector>
#define CPPHTTPLIB_OPENSSL_SUPPORT

class TNtfyNotifier {
private:
	std::string _topic;

	void _send(const std::string &title, const std::string &message, int priority = 3,
	           const std::string &tag = "") const;

	/// Body shared by the three parameter notifications: one line per monitored quantity.
	[[nodiscard]] static std::string _format_param_stats(const diagnostics::TReport &report);

public:
	TNtfyNotifier();

	[[nodiscard]] std::string get_topic_url() const;

	void notify_start(const std::vector<std::string> &tree_names,
	                  const std::vector<size_t> &leaf_counts, size_t n_iterations, size_t n_burnin,
	                  size_t n_burnin_iters) const;

	void notify_burnin_round(size_t total_rounds, const diagnostics::TReport &report) const;

	void notify_burnin_finished(const diagnostics::TReport &report) const;

	void notify_mcmc_finished(const diagnostics::TReport &report) const;
};
