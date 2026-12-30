#include "report.h"

#include <sstream>

namespace report {

std::string title(std::string_view run_name, std::string_view phase) {
	std::string result(run_name);
	result += " · ";
	result += phase;
	return result;
}

TMessage started(const TRunFacts &run) {
	std::ostringstream body;
	for (const auto &tree : run.trees) {
		body << "- " << tree.name << ": " << tree.leaves << " leaves\n";
	}
	body << "- data: ";
	for (size_t i = 0; i < run.data_sources.size(); ++i) {
		body << (i > 0 ? ", " : "") << run.data_sources[i];
	}
	body << "\n";
	if (run.mass_spec) {
		body << "- mass spec: " << run.mass_spec->runs << " runs, " << run.mass_spec->features
		     << " features, τ = " << run.mass_spec->tau << ", ρ = " << run.mass_spec->rho << "\n";
	}
	body << "- " << run.iterations << " iterations";
	if (run.burnin_rounds == 0) {
		body << ", no burn-in\n";
	} else {
		body << " after " << run.burnin_rounds << " burn-in rounds of " << run.burnin_iterations
		     << "\n";
	}
	body << "- " << run.threads << " threads, seed " << run.seed << "\n";
	body << "- commit " << run.commit;

	TMessage message;
	message.title    = title(run.name, "started");
	message.body     = body.str();
	message.tags     = {"rocket"};
	message.markdown = true;
	message.sequence = "started";
	return message;
}

} // namespace report
