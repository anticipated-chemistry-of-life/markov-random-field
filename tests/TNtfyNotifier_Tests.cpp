#include "ntfy/TNtfyNotifier.h"
#include "ntfy/httplib.h"
#include "gtest/gtest.h"
#include <nlohmann/json.hpp>

#include <chrono>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

namespace {

using std::chrono::seconds;

/// A local server in place of ntfy. It keeps the delay of every published message, empty for one
/// without, and counts the cancellations.
class TLocalNtfy {
private:
	httplib::Server _server;
	std::thread _thread;
	std::mutex _mutex;
	std::vector<std::string> _delays;
	size_t _cancellations = 0;
	int _port             = 0;

public:
	TLocalNtfy() {
		_server.Post("/", [this](const httplib::Request &request, httplib::Response &) {
			const std::lock_guard lock(_mutex);
			_delays.push_back(nlohmann::json::parse(request.body).value("delay", ""));
		});
		_server.Delete(".*", [this](const httplib::Request &, httplib::Response &) {
			const std::lock_guard lock(_mutex);
			++_cancellations;
		});
		_port   = _server.bind_to_any_port("127.0.0.1");
		_thread = std::thread([this] { _server.listen_after_bind(); });
		_server.wait_until_ready();
	}
	~TLocalNtfy() {
		_server.stop();
		_thread.join();
	}

	[[nodiscard]] std::string address() const {
		return "http://127.0.0.1:" + std::to_string(_port);
	}
	[[nodiscard]] std::vector<std::string> delays() {
		const std::lock_guard lock(_mutex);
		return _delays;
	}
	[[nodiscard]] size_t cancellations() {
		const std::lock_guard lock(_mutex);
		return _cancellations;
	}
};

constexpr std::chrono::milliseconds settle_time{200};

report::TMessage alert(seconds delay) {
	report::TMessage message;
	message.title    = "run · went silent";
	message.sequence = report::silent_sequence;
	message.delay    = delay;
	return message;
}

TNtfyNotifier notifier_of(const TLocalNtfy &server) {
	return TNtfyNotifier({server.address(), "topic", "run", "id", settle_time});
}

} // namespace

TEST(Notifier, an_alert_scheduled_too_soon_after_another_goes_out_later) {
	TLocalNtfy server;
	auto notifier = notifier_of(server);

	notifier.send(alert(seconds(10)));
	// The server may not have stored the first one yet, so these would not replace it.
	notifier.send(alert(seconds(20)));
	notifier.send(alert(seconds(75)));
	notifier.send_held_alert();
	EXPECT_EQ(server.delays(), (std::vector<std::string>{"10s"}));

	std::this_thread::sleep_for(settle_time);
	notifier.send_held_alert();
	notifier.send_held_alert();
	// Only the latest one is still of use.
	EXPECT_EQ(server.delays(), (std::vector<std::string>{"10s", "75s"}));
}

TEST(Notifier, a_message_without_a_delay_is_never_held) {
	TLocalNtfy server;
	auto notifier = notifier_of(server);

	notifier.send(alert(seconds(10)));
	notifier.send(alert(seconds(0)));
	notifier.send(alert(seconds(0)));

	EXPECT_EQ(server.delays(), (std::vector<std::string>{"10s", "", ""}));
}

TEST(Notifier, a_cancellation_also_drops_the_held_alert) {
	TLocalNtfy server;
	auto notifier = notifier_of(server);

	notifier.send(alert(seconds(10)));
	notifier.send(alert(seconds(75)));
	notifier.cancel_silent_alert();
	notifier.send_held_alert();

	EXPECT_EQ(server.delays(), (std::vector<std::string>{"10s"}));
	EXPECT_EQ(server.cancellations(), 1u);
}
