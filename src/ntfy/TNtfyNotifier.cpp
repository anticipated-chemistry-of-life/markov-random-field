#include "TNtfyNotifier.h"
#include "coretools/Main/TLog.h"

#include "./httplib.h"
#include <nlohmann/json.hpp>
#include <uuid.h>

#include <random>
#include <thread>

using json = nlohmann::json;

namespace {

/// Makes one request to `server`. Returns why it failed, or nothing if it succeeded. It never
/// throws, because the chain must go on whatever happens here.
template<typename Request> std::string failure_of(const std::string &server, Request request) {
	try {
		httplib::Client client(server);
		client.set_connection_timeout(5);
		client.set_read_timeout(10);
		const auto result = request(client);
		if (!result) { return httplib::to_string(result.error()); }
		if (result->status < 200 || result->status >= 300) {
			return "HTTP status " + std::to_string(result->status);
		}
	} catch (const std::exception &error) { return error.what(); }
	return {};
}

} // namespace

TNtfyNotifier::TNtfyNotifier(TNtfySettings settings) : _settings(std::move(settings)) {
	if (_settings.topic.empty()) {
		coretools::instances::logfile().list("No --ntfy_topic, so this run sends no notification.");
		return;
	}
	while (_settings.server.ends_with('/')) { _settings.server.pop_back(); }
	if (_settings.run_id.empty()) {
		std::random_device rd;
		auto seed = std::array<std::random_device::result_type, std::mt19937::state_size>{};
		std::generate(seed.begin(), seed.end(), std::ref(rd));
		std::seed_seq seq(seed.begin(), seed.end());
		std::mt19937 engine(seq);
		uuids::uuid_random_generator gen{engine};
		_settings.run_id = uuids::to_string(gen());
	}
	coretools::instances::logfile().list("Sending notifications to ", _settings.server, "/",
	                                     _settings.topic, " as run '", _settings.run_name, "' (id ",
	                                     _settings.run_id, ").");
}

void TNtfyNotifier::send(const report::TMessage &message) {
	if (_settings.topic.empty()) { return; }
	if (message.delay.count() == 0) {
		_post(message);
		return;
	}
	_held = message;
	send_held_alert();
}

void TNtfyNotifier::send_held_alert() {
	if (!_held) { return; }
	if (_scheduled_at &&
	    std::chrono::steady_clock::now() - *_scheduled_at < _settings.settle_time) {
		return;
	}
	_post(*_held);
	// Also after a failure: the server may hold the message even if its answer got lost.
	_scheduled_at = std::chrono::steady_clock::now();
	_held.reset();
}

void TNtfyNotifier::_post(const report::TMessage &message) const {
	const auto failure = failure_of(_settings.server, [&](httplib::Client &client) {
		json payload;
		payload["topic"]    = _settings.topic;
		payload["title"]    = message.title;
		payload["message"]  = message.body;
		payload["priority"] = message.priority;
		if (!message.tags.empty()) { payload["tags"] = message.tags; }
		if (message.markdown) { payload["markdown"] = true; }
		if (!message.sequence.empty()) {
			payload["sequence_id"] = _settings.run_id + "-" + message.sequence;
		}
		if (message.delay.count() > 0) {
			payload["delay"] = std::to_string(message.delay.count()) + "s";
		}
		return client.Post("/", payload.dump(), "application/json");
	});

	if (!failure.empty()) {
		coretools::instances::logfile().warning("Notification '", message.title,
		                                        "' was not delivered to ", _settings.server, ": ",
		                                        failure);
	}
}

void TNtfyNotifier::cancel_silent_alert() {
	_held.reset();
	if (!_scheduled_at) { return; }
	std::this_thread::sleep_until(*_scheduled_at + _settings.settle_time);

	const std::string id = _settings.run_id + "-" + std::string(report::silent_sequence);
	const auto failure   = failure_of(_settings.server, [&](httplib::Client &client) {
		return client.Delete("/" + _settings.topic + "/" + id);
	});

	if (!failure.empty()) {
		coretools::instances::logfile().warning("The scheduled notification '", id,
		                                        "' was not cancelled at ", _settings.server, ": ",
		                                        failure);
	}
}
