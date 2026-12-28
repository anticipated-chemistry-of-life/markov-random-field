//
// The two-state process of one clique, discretised onto a bin grid.
//
// One clique carries one alpha and one nu (GLOSSARY.md, "Alpha", "Nu"), which together define a
// two-state continuous-time Markov chain on the tree's branches:
//
//     Lambda = [[  -alpha * nu   ,     alpha * nu   ],
//               [ (1-alpha) * nu , (alpha - 1) * nu ]]
//
// Branches are only ever bins, so what the likelihood actually needs is one transition matrix per
// bin. This module holds exactly those, plus the stationary distribution the roots are drawn from.
//
// The grid is built by *recursion*, not by evaluating each bin's own branch length: the closed form
// is used exactly twice, for `P_0 = expm(Lambda * Delta / 2)` and the step `expm(Lambda * Delta)`,
// and then `P_k = P_{k-1} * step`. That divergence from the Python reference, which does evaluate
// per bin, is deliberate and load-bearing; see docs/adr/0003 before simplifying it away.
//
// A grid is immutable: it is a value derived from (alpha, nu, bins) and nothing else. A Metropolis
// proposal builds a second one and the caller keeps whichever it accepts, which is why there is no
// "try" state, no accept hook, and no `UseTry` template parameter anywhere in the interface.
//

#ifndef ACOL_TTRANSITIONGRID_H
#define ACOL_TTRANSITIONGRID_H

#include "TBinGrid.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

/// One clique's transition matrices, one per bin, plus its stationary distribution.
class TTransitionGrid {
private:
	/// A bin whose `nu * t` exceeds this gets exact (1-alpha, alpha) rows instead of the walked
	/// matrix. Threshold from
	/// https://github.com/anticipated-chemistry-of-life/RMF-manuscript/blob/34ac59ccf4b6e70135dd22d13a8604d690965725/R-scripts/when_to_use_stationary_for_P.R
	///
	/// It was derived as `nu > 25` at a branch length of 1, and is applied per bin as `nu * t > 25`
	/// so that it means the same thing at every bin: the decay term `exp(-nu * t)` it drops is
	/// below 1.4e-11 wherever it applies. Grid lengths rise with the bin, so the stationary bins
	/// are always a tail of the grid, and a grid can be walked below the threshold and stationary
	/// above it.
	///
	/// Neutrality (ADR-0001) holds only where every bin is past the threshold, i.e.
	/// `nu * Delta / 2 > 25`; a pinned dimension needs a nu large against the *shortest* bin.
	static constexpr double STATIONARY_DECAY_THRESHOLD = 25.0;

	/// `_matrices[bin][from * 2 + to]` is P(child = to | parent = from) across that bin's branch.
	std::vector<std::array<double, 4>> _matrices;
	double _alpha = 0.0;

	/// `expm(Lambda * t)` in closed form. The generator has eigenvalues 0 and -nu, so its
	/// exponential collapses to a single decay term and needs no numerical routine.
	static std::array<double, 4> transition(double alpha, double nu, double t) {
		const double decay = std::exp(-nu * t);
		return {1.0 - alpha + alpha * decay, alpha * (1.0 - decay), (1.0 - alpha) * (1.0 - decay),
		        alpha + (1.0 - alpha) * decay};
	}

	/// Rows sum to 1, so only the first column is multiplied out and the second is the remainder.
	static std::array<double, 4> product(const std::array<double, 4> &first,
	                                     const std::array<double, 4> &second) {
		std::array<double, 4> out{};
		out[0] = first[0] * second[0] + first[1] * second[2];
		out[1] = 1.0 - out[0];
		out[2] = first[2] * second[0] + first[3] * second[2];
		out[3] = 1.0 - out[2];
		return out;
	}

public:
	TTransitionGrid(double alpha, double nu, const TBinGrid &bins) : _alpha(alpha) {
		_matrices.resize(bins.n_bins());

		const double delta = bins.delta();
		// Step matrix is also called matrix alpha in the supplementary notes.
		const auto step    = transition(alpha, nu, delta);
		// The first bin is half a step in, since bin k stands for the length at its centre. Only
		// these two matrices are evaluated directly; the rest of the grid is walked by repeated
		// multiplication. See docs/adr/0003 for why this is not a loop over `transition`.
		auto matrix        = transition(alpha, nu, delta / 2.0);

		// The walk carries the previous bin's matrix instead of reading it back out of the vector.
		// `_matrices[0]` after a `resize` leaves gcc unable to rule out a grid of no bins, which
		// `TBinGrid` refuses (TBinGrid.h) where this constructor cannot see it -- so at -O3 it
		// warns about dereferencing the null an empty vector hands back, and -Werror stops the
		// build. Indexing nothing also states the invariant better than a guard would.
		size_t bin = 0;
		for (auto it = _matrices.begin(); it != _matrices.end(); ++it, ++bin) {
			if (nu * bins.grid_branch_length(bin) > STATIONARY_DECAY_THRESHOLD) {
				std::fill(it, _matrices.end(),
				          std::array<double, 4>{1.0 - alpha, alpha, 1.0 - alpha, alpha});
				return;
			}
			*it    = matrix;
			matrix = product(matrix, step);
		}
	}

	/// `P(child = to | parent = from)` across a branch sitting in `bin`.
	[[nodiscard]] double probability(size_t bin, bool from, bool to) const {
		return _matrices[bin][static_cast<size_t>(from) * 2 + static_cast<size_t>(to)];
	}

	/// The stationary probability of a state, which is what a root is drawn from.
	[[nodiscard]] double stationary(bool state) const { return state ? _alpha : 1.0 - _alpha; }

	[[nodiscard]] double alpha() const { return _alpha; }
	[[nodiscard]] size_t n_bins() const { return _matrices.size(); }

	/// Every bin's matrix, in bin order. `TTransitionGridTable` (TTransitionGridTable.h) reads
	/// this once, to copy a newly-installed grid into its own contiguous storage; nothing else
	/// needs the bins in bulk.
	[[nodiscard]] std::span<const std::array<double, 4>> matrices() const { return _matrices; }
};

#endif // ACOL_TTRANSITIONGRID_H
