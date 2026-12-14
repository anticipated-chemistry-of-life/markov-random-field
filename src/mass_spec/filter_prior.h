#pragma once

#include "coretools/Main/TRandomGenerator.h"
#include "mass_spec/filter_grid.h"
#include "stattools/Priors/TStochasticBase.h"
#include <array>
#include <cmath>
#include <string>
#include <string_view>

/// The fixed Beta(a, b) prior on a filter index, a byte on the grid of mass_spec/filter_grid.h.
///
/// stattools' TBetaFixed needs a floating point type, so it cannot sit on a byte. This prior gives
/// index `i` the Beta mass of its bin, `F((i+1)/255) - F(i/255)`, read from the table
/// `filter_grid::beta_log_bin_masses` builds once, when the parameters are set. The table has
/// 255 entries whatever `Type::max()` is: stattools sets the prior's parameters before
/// `TMSMSData` caps `Type::max()`, so nothing here may depend on it.
///
/// The parameters are written 'a,b', like those of stattools' Beta priors.
template<typename Derived, typename Type, size_t NumDim>
class TBinnedBetaFixed : public stattools::prior::TStochasticBase<Derived, Type, NumDim> {
private:
	using typename stattools::prior::TStochasticBase<Derived, Type, NumDim>::Storage;
	using typename stattools::prior::TStochasticBase<Derived, Type, NumDim>::UpdatedStorage;

	std::array<double, filter_grid::N_ENTRIES> _log_mass{};
	std::array<double, filter_grid::N_ENTRIES> _mass{};
	double _total_mass = 0.0;

	void _simulateUnderPrior(Storage *Data) override {
		for (size_t i = 0; i < Data->size(); ++i) {
			const auto index = coretools::instances::randomGenerator().pickOneRawProbabilities(
			    _mass, _total_mass);
			(*Data)[i] = static_cast<Type>(index);
		}
	}

public:
	~TBinnedBetaFixed() override = default;

	std::string name() const override { return "binned_beta"; }

	void setFixedPriorParameters(std::string_view Params) override {
		const auto [a, b] = filter_grid::parse_beta_parameters(Params);
		_log_mass         = filter_grid::beta_log_bin_masses(a, b);
		_total_mass       = 0.0;
		for (size_t i = 0; i < _mass.size(); ++i) {
			_mass[i] = std::exp(_log_mass[i]);
			_total_mass += _mass[i];
		}
	}

	double getDensity(const Storage &Data, size_t i) const override {
		return _mass[static_cast<uint8_t>((Type)Data[i])];
	}

	double getLogDensity(const Storage &Data, size_t i) const override {
		return _log_mass[static_cast<uint8_t>((Type)Data[i])];
	}

	double getLogDensityRatio(const UpdatedStorage &Data, size_t i) const override {
		return _log_mass[static_cast<uint8_t>((Type)Data[i])] -
		       _log_mass[static_cast<uint8_t>(Data[i].oldValue())];
	}
};
