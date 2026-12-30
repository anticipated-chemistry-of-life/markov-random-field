#pragma once

#include "report.h"
#include <chrono>
#include <optional>
#include <string>
#include <string_view>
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
	/// When the latest scheduled message went out.
	mutable std::optional<std::chrono::steady_clock::time_point> _scheduled_at;

public:
	explicit TNtfyNotifier(TNtfySettings settings);

	[[nodiscard]] const std::string &run_name() const { return _settings.run_name; }

	/// Sends `message`, and does nothing without a topic. A send that fails or that the server
	/// rejects is logged as a warning. It is not retried, and it never throws.
	void send(const report::TMessage &message) const;

	/// Deletes the scheduled message named `sequence`, if this run sent one. It waits first
	/// when the message is very new, because the server may not have stored it yet. A
	/// cancellation that fails is logged as a warning, and it never throws.
	void cancel(std::string_view sequence) const;
};
