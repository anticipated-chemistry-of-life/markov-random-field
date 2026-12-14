#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

static constexpr uint32_t MAX_NUMBER_OF_MOLECULES = (1 << 24) - 1;
static constexpr size_t NUMBER_OF_TREES           = 2;
using IndexArray                                  = std::array<size_t, NUMBER_OF_TREES>;

/// The product of a container's elements, accumulated in the container's own value type.
///
/// `coretools::containerProduct` accumulates in `std::accumulate`'s init-value type, which is the
/// bare literal `1` -- `int`, 32 bits -- regardless of what `Container::value_type` is. A
/// container space whose dimensions multiply past `INT_MAX` (e.g. two leaf counts north of about
/// 46000 each) then silently truncates: the size a storage allocates or bounds-checks against is
/// wrong, and every linear index computed the same space's own, correctly widened, arithmetic
/// reads as "outside the container" even though it is not. This is that function with the
/// accumulator's type pinned to `Container::value_type` from the first multiply.
template<typename Container>
[[nodiscard]] constexpr typename Container::value_type container_product(const Container &vs) {
	typename Container::value_type product{1};
	for (const auto &v : vs) { product *= v; }
	return product;
}

// The largest index TypeFilterProbability's domain can reach. stattools's automatic
// state-posterior tracking (TParameter::_initMeanVar) sizes a uint8_t counter to Type::max()+1
// slots for any byte-domain parameter, so max cannot be 255. TMSMSData's constructor calls
// TypeFilterProbability::setMax(MAX_FILTER_PROBABILITY_INDEX) once, before the parameter's
// storage is sized.
static constexpr uint8_t MAX_FILTER_PROBABILITY_INDEX = 254;

/// How many bins of a mass-spec weight one nat spans. Bin `b` stands for a weight whose log is
/// `-b / 16` below its feature's largest weight. See ADR-0018.
static constexpr double CALIBRATION_BINS_PER_NAT = 16.0;

/// The weight each bin stands for relative to its feature's largest weight, in linear space. Bin 0
/// is the largest weight, a candidate's likelihood ratio or the unknown weight. Bin 255 is the
/// floor, `e^(-255/16)`.
inline const std::array<double, 256> RELATIVE_CALIBRATION_SCORE = [] {
	std::array<double, 256> scores{};
	for (size_t b = 0; b < scores.size(); ++b) {
		scores[b] = std::exp(-static_cast<double>(b) / CALIBRATION_BINS_PER_NAT);
	}
	return scores;
}();
