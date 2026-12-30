#include "TNtfyNotifier.h"
#include "coretools/Main/TLog.h"

#include "./httplib.h"
#include <nlohmann/json.hpp>
#include <uuid.h>

#include <random>

using json = nlohmann::json;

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

void TNtfyNotifier::send(const report::TMessage &message) const {
	if (_settings.topic.empty()) { return; }

	// The chain must go on whatever happens here.
	std::string failure;
	try {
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

		httplib::Client client(_settings.server);
		client.set_connection_timeout(5);
		client.set_read_timeout(10);
		const auto result = client.Post("/", payload.dump(), "application/json");
		if (!result) {
			failure = httplib::to_string(result.error());
		} else if (result->status < 200 || result->status >= 300) {
			failure = "HTTP status " + std::to_string(result->status);
		}
	} catch (const std::exception &error) { failure = error.what(); }

	if (!failure.empty()) {
		coretools::instances::logfile().warning("Notification '", message.title,
		                                        "' was not delivered to ", _settings.server, ": ",
		                                        failure);
	}
}
