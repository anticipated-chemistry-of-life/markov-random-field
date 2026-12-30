#include "TNtfyNotifier.h"
#include "coretools/Main/TLog.h"

#include "./httplib.h"
#include <nlohmann/json.hpp>
#include <uuid.h>

#include <iomanip>
#include <random>
#include <sstream>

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

std::string TNtfyNotifier::_format_param_stats(const std::vector<std::string> &dim_names,
                                               const std::vector<ParamStats> &gamma_stats,
                                               const std::vector<NamedStats> &scalar_stats) {
	std::ostringstream msg;
	msg << std::setprecision(6);
	for (size_t i = 0; i < dim_names.size(); ++i) {
		msg << "gamma_" << dim_names[i] << ": mean=" << gamma_stats[i].mean
		    << " var=" << gamma_stats[i].var << " sd=" << gamma_stats[i].sd << "\n";
	}
	for (size_t i = 0; i < scalar_stats.size(); ++i) {
		if (i > 0) { msg << "\n"; }
		msg << scalar_stats[i].name << ": mean=" << scalar_stats[i].stats.mean
		    << " var=" << scalar_stats[i].stats.var << " sd=" << scalar_stats[i].stats.sd;
	}
	return msg.str();
}

void TNtfyNotifier::_send_parameters(std::string_view phase,
                                     const std::vector<std::string> &dim_names,
                                     const std::vector<ParamStats> &gamma_stats,
                                     const std::vector<NamedStats> &scalar_stats, int priority,
                                     const std::string &tag) const {
	report::TMessage message;
	message.title    = report::title(_settings.run_name, phase);
	message.body     = _format_param_stats(dim_names, gamma_stats, scalar_stats);
	message.priority = priority;
	message.tags     = {tag};
	send(message);
}

void TNtfyNotifier::notify_burnin_round(size_t round, size_t total_rounds,
                                        const std::vector<std::string> &dim_names,
                                        const std::vector<ParamStats> &gamma_stats,
                                        const std::vector<NamedStats> &scalar_stats) const {
	_send_parameters("burn-in " + std::to_string(round) + "/" + std::to_string(total_rounds),
	                 dim_names, gamma_stats, scalar_stats, 2, "white_check_mark");
}

void TNtfyNotifier::notify_burnin_finished(const std::vector<std::string> &dim_names,
                                           const std::vector<ParamStats> &gamma_stats,
                                           const std::vector<NamedStats> &scalar_stats) const {
	_send_parameters("burn-in finished", dim_names, gamma_stats, scalar_stats, 2,
	                 "white_check_mark");
}

void TNtfyNotifier::notify_mcmc_finished(const std::vector<std::string> &dim_names,
                                         const std::vector<ParamStats> &gamma_stats,
                                         const std::vector<NamedStats> &scalar_stats) const {
	_send_parameters("finished", dim_names, gamma_stats, scalar_stats, 4, "tada");
}
