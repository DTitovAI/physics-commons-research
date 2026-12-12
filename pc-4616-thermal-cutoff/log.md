# Research and verification record

12 December 2026 · Denis Titov · PC‑4616

1. Fixed the Fourier Galerkin model and the prescribed noise exponent using the public problem and its sources. Distinguished total thermal input, thermally populated energy and a resolved statistic. Discarding the dissipation in the raw energy estimate leaves a diverging term.
2. Derived two density bounds using a Fourier splitting inequality with an explicit dimension factor. Applied the estimate to the work weight near the beginning of an interval and to the ordinary density near its end. Used a mesh and a scalar martingale bound to obtain the energy estimates.
3. Applied the ordinary density bound to a dissipation ellipsoid, then used the angular longitudinal multiplier to get a non-equilibrium floor and the strong-compactness obstruction. Both the fixed-separation and moving-separation statements are retained.
4. Applied the smooth comparison from PC‑714 to the actual stochastic dynamics using the work estimate. Tested the need for a positive randomness argument with a critical but very sparse steady shear. This example has no positive turbulent cascade.
5. Checked whether diverging microscopic energy necessarily enters the resolved equation. The integrated Fisher estimate and a quadratic integration by parts remove the high band in weak momentum tests. A separate Gaussian reference on each band yields the energy test at typical positive starts. This led to the compensated compactness condition. It does not prove a positive limiting variance.
6. Replayed 400 exact work conjugations, 342 projected stress matrices, 14 lattice counts and exponent checks. A deliberate wrong work sign failed 375 nondegenerate tests. The numerical checks included 800 scalar Ornstein–Uhlenbeck calculations by Gaussian conditioning, five three-dimensional Galerkin drifts, 80 angular quadratures, six determinant ratios and 32 correlated Gaussian tests of the mixed terms. Dropping one cross term failed all 32 controls.
7. Lean checked eleven auxiliary scalar statements locally. The arguments about entropy, weak equations, probability and limits are written proofs awaiting review.

OpenAI Codex assisted with literature comparison, mathematics, writing, implementation and testing. The transcript contains selected local verification steps, readbacks and outputs, excluding private conversation. [Earlier work and scope](sources.md). The public catalogue lists expert review.
