#pragma once

#include "report.h"
#include <chrono>
#include <optional>
#include <string>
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
	/// ntfy.sh stores a scheduled message up to about a second after it accepts it. Until then, a
	/// replacement or a cancellation does not find the message.
	std::chrono::milliseconds settle_time{3000};
};

class TNtfyNotifier {
private:
	TNtfySettings _settings;
	/// When the latest "went silent" alert went out.
	std::optional<std::chrono::steady_clock::time_point> _scheduled_at;
	/// The latest alert, while it is too soon to replace the one before it.
	std::optional<report::TMessage> _held;

	void _post(const report::TMessage &message) const;

public:
	explicit TNtfyNotifier(TNtfySettings settings);

	[[nodiscard]] const std::string &run_name() const { return _settings.run_name; }

	/// Sends `message`, and does nothing without a topic. A send that fails or that the server
	/// rejects is logged as a warning. It is not retried, and it never throws.
	///
	/// A delayed message is the "went silent" alert. One that follows another within
	/// `settle_time` would not replace it, so the notifier holds it for `send_held_alert`.
	void send(const report::TMessage &message);

	/// Sends the held alert once `settle_time` has passed. The chain calls this at every
	/// iteration, so that it never waits for the server.
	void send_held_alert();

	/// Deletes the scheduled "went silent" alert, if this run sent one. It waits first when the
	/// alert is very new, because the server may not have stored it yet. A cancellation that
	/// fails is logged as a warning, and it never throws.
	void cancel_silent_alert();
};
