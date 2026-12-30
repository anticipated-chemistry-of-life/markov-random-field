#pragma once

#include "diagnostics/TRecorder.h"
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
private:
	TNtfySettings _settings;

	void _send_report(std::string_view phase, const diagnostics::TReport &report, int priority,
	                  const std::string &tag) const;

	/// Body shared by the three parameter notifications: one line per monitored quantity.
	[[nodiscard]] static std::string _format_param_stats(const diagnostics::TReport &report);

public:
	explicit TNtfyNotifier(TNtfySettings settings);

	[[nodiscard]] const std::string &run_name() const { return _settings.run_name; }

	/// Sends `message`, and does nothing without a topic. A send that fails or that the server
	/// rejects is logged as a warning. It is not retried, and it never throws.
	void send(const report::TMessage &message) const;

	void notify_burnin_round(size_t total_rounds, const diagnostics::TReport &report) const;

	void notify_burnin_finished(const diagnostics::TReport &report) const;

	void notify_mcmc_finished(const diagnostics::TReport &report) const;
};
