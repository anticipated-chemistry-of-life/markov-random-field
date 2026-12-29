#include "coretools/Main/TRandomGenerator.h"
#include "coretools/Types/TStringHash.h"
#include "coretools/Types/commonWeakTypes.h"
#include "mass_spec/filter_grid.h"
#include "mass_spec/filter_prior.h"
#include "stattools/ParametersObservations/TObservationBase.h"
#include "stattools/ParametersObservations/TParameterBase.h"
#include "gtest/gtest.h"
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace {

// The filter index type with its own max, as TMSMSData sets it, so no other test sees the cap.
using Index   = coretools::UnsignedInt8WithMax<coretools::toHash("filter_prior_test")>;
using Prior   = TBinnedBetaFixed<stattools::TParameterBase, Index, 2>;
using Storage = coretools::TMultiDimensionalStorage<stattools::TValueUpdated<Index>, 2>;

/// The node below the prior. The prior reads only `hasFixedInitialValue()` from it.
class TStubNode : public stattools::TObservationBase {
	std::string _name = "stub";
	stattools::TObservationDefinition _definition;

public:
	const std::string &name() const override { return _name; }
	void tellBoxAboveIfPriorParametersChanged() override {}
	void tellBoxAboveToInitStorage() override {}
	void constructDAG(stattools::TDAG &, stattools::TDAG &) override {}
	void guessInitialValues() override {}
	void tellBoxAboveThatOneBurninFinished() override {}
	void tellBoxAboveThatBurninFinished() override {}
	void tellBoxAboveThatMCMCFinished() override {}
	double getSumLogPriorDensity() const override { return 0.0; }
	void simulateUnderPrior() override {}
	void writeToTrace(coretools::TOutputMaybeRcppFile &) const override {}
	void writeToSummary(stattools::MCMCFiles, coretools::TOutputMaybeRcppFile &) const override {}
	void fillNames(std::vector<std::string> &) const override {}
	stattools::TObservationDefinition &getDefinition() override { return _definition; }
};

class TFilterPrior : public ::testing::Test {
protected:
	void SetUp() override { Index::setMax(254); }
};

TEST_F(TFilterPrior, the_log_density_is_the_log_bin_mass) {
	Prior prior;
	prior.setFixedPriorParameters("0.2,0.7");
	const auto logs = filter_grid::beta_log_bin_masses(0.2, 0.7);

	Storage data({1, 4});
	const uint8_t indices[] = {0, 100, 127, 254};
	for (size_t i = 0; i < 4; ++i) { data[i].initBoth(Index(indices[i])); }
	for (size_t i = 0; i < 4; ++i) {
		EXPECT_DOUBLE_EQ(prior.getLogDensity(data, i), logs[indices[i]]) << int(indices[i]);
		EXPECT_DOUBLE_EQ(prior.getDensity(data, i), std::exp(logs[indices[i]])) << int(indices[i]);
	}
}

TEST_F(TFilterPrior, the_log_density_ratio_is_the_difference_of_the_log_bin_masses) {
	Prior prior;
	prior.setFixedPriorParameters("0.5,0.5");
	const auto logs = filter_grid::beta_log_bin_masses(0.5, 0.5);

	Storage data({1, 3});
	const uint8_t from[] = {127, 0, 200};
	const uint8_t to[]   = {0, 254, 201};
	for (size_t i = 0; i < 3; ++i) {
		data[i].initBoth(Index(from[i]));
		data[i] = Index(to[i]);
	}
	for (size_t i = 0; i < 3; ++i) {
		EXPECT_DOUBLE_EQ(prior.getLogDensityRatio(data, i), logs[to[i]] - logs[from[i]])
		    << int(from[i]) << " to " << int(to[i]);
	}
	// A U shape: leaving the middle for an end gains log mass.
	EXPECT_GT(prior.getLogDensityRatio(data, 0), 2.0);
}

TEST_F(TFilterPrior, a_simulation_draws_the_indices_with_the_bin_masses) {
	Prior prior;
	prior.setFixedPriorParameters("0.5,0.5");
	const auto masses = filter_grid::beta_bin_masses(0.5, 0.5);

	constexpr size_t n = 400'000;
	Storage data({1, n});
	TStubNode node;
	prior.addBelow(&node, &data);
	coretools::instances::randomGenerator().setSeed(7, true);
	prior.simulateUnderPrior();

	std::vector<double> counts(filter_grid::N_ENTRIES, 0.0);
	for (size_t i = 0; i < n; ++i) { counts[static_cast<uint8_t>((Index)data[i])] += 1.0; }
	for (const size_t i : {size_t{0}, size_t{1}, size_t{127}, size_t{253}, size_t{254}}) {
		const double share = counts[i] / static_cast<double>(n);
		const double sd    = std::sqrt(masses[i] * (1.0 - masses[i]) / static_cast<double>(n));
		EXPECT_NEAR(share, masses[i], 5.0 * sd) << i;
	}
	// Arcsine law: an end bin holds about 0.040 of the mass and the middle bin about 0.0025.
	EXPECT_GT(counts[0] + counts[254], 10.0 * counts[127]);
}

} // namespace
