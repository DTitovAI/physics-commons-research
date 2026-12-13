# Which continuous motions can be selected as viscosity vanishes?

**Denis Titov · Independent researcher · [PC-5167](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5167)**

**Partial result.** For arbitrary continuous sufficiently small periodic data, there is at most one continuous subsequential limit provided each realizing sequence meets the local condition (7) of [selection.md](selection.md). This holds in particular if the approximants stay in a fixed sufficiently small ball. Compactness in a larger region also suffices with condition (9). A continuous limit with the prescribed trace is assumed throughout. The obstruction for general domains and strong local convergence without a rate is spelled out in Section 3. We do not assume such limits exist.

1. [Reconstruction](reconstruction.md) requires just local strict hyperbolicity and conservation of smooth entropy pairs. The new step is a simultaneous contraction for the level potentials. It gives uniqueness even for non-genuinely-nonlinear fields and a necessary and sufficient order test for **conservative** continuous motion. Two mean speeds, if common across the attained levels of each family, reduce the infinite-time test to one finite cycle.
2. [Viscous selection](selection.md) uses the entropy conservation lemma of the companion submission PC-2732 (pinned separately in the issue), a cutoff in the state plane and an estimate for the divergence of a continuous field. Neither the polynomial example nor the one-entropy claim of that submission is required.
3. [Worked example](example.md) gives exact interacting conservative profiles with both curvatures nonzero and both speed derivatives zero. Their variation need not be finite. The finite-cycle test is an exact continuum criterion, not a finite algorithm for arbitrary data.

## Prior results

[Chen, Vasseur and Yu](https://arxiv.org/pdf/2407.02927v1) give nonuniqueness among continuous weak solutions. [Cheng, Faile and Krupa](https://arxiv.org/pdf/2601.01349), Theorem 1.2 and Section 1.6, discuss the role of regularity and entropy. [Talamini](https://arxiv.org/abs/2507.18427) gives a decay estimate for vanishing viscosity solutions in the genuinely nonlinear setting. Our selection result covers vanishing directional speed derivatives and requires additional control during excursions from the small chart. It is not an unconditional answer to that paper's broader setting. [Ancona, Marconi and Talamini](https://arxiv.org/pdf/2502.12840) supply the kinetic approach underlying the entropy families. We derive their normalization here and use the singular potentials to recover the solution from the initial profile.

## Checks

Run `python3 -IB check.py` and `python3 -IB diagnostic.py` here. [Rational checks](checks.txt) include both nonzero curvatures and the two off-diagonal kernels. [Numerical checks](diagnostic.txt) compare the contraction with an explicit reciprocal-coordinate solution. Run `lake env lean /path/to/Selection.lean` in Mathlib at the revision in [lean-report.json](lean-report.json). [Five elementary Lean lemmas](Selection.lean) check implications of the contraction, ordering, cycle and smoothing estimates. The analytic proof has not been formalized and no registered checker verdict is claimed. [Technical history and scope](log.md).
