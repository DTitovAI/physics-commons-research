# Rank transfer in a fully connected resistor network

[Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90237) · [proposal 2396](https://github.com/OpenRSI-Foundation/physics-commons/issues/2396) · Work begun 17 December 2026 UTC.

Goal. Reach every size with the two fixed readouts and all conductances independent. A positive point can be obtained from a signed or limiting calculation provided a nonzero rational minor is proved on the physical domain. If the induction does not close, seek a uniform lower bound or exact small-size certificates. Do not infer generic full rank from simulation or a count of low-degree polynomial invariants.

The ladder result of Dolgikh motivates a singular elimination, but shorting the new vertex to one terminal duplicates the old edges to that terminal. Individual duplicate directions are invisible at order zero. The lifting problem must include both their differences and the new terminal variables. I will test how much of the first correction is an exact differential. Rank testing under an enlargement also occurred in the earlier cut calculations for Problems 14 and 76, with different variables.

## Main reduction

Eliminate the hidden voltages while keeping both readouts. The metric changes and contributes a projection to the hidden brackets. The first displacement of hidden variables is removable by a coordinate change. The skew part of the next displacement gives ten oriented areas, with a separate radial rate. A fixed set of fifteen words supplies all the required coefficients. The possible conormal is determined by testing two types of vanishing fields against translations. A symmetric and a skew equation are both needed. Writing the second derivative constraint with brackets avoids using a regular foliation through the zero-link point.

## Comparison and extension

The initial public listing search gave no other solution. A subsequent check found [Bo Chen's complete-network argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/2487). Our complete-network draft and interpolation test were already in the local technical record. After reading that submission and the proposal supplements I tracked the lengths through the projected fields and tested which assumptions about the hidden graph and metric were used. An arbitrary hidden subgraph gives the same derivative argument. Changing the grounded block by a fixed invertible linear map retains the key injectivity. The finite word bound follows by using $J$ on the list of third-column values, then counting each differentiated combination. The revised proof uses a nonnegative boundary point.

## Checks

The integer determinant was recomputed by a separate direct-polynomial test at selected parameters modulo a prime. Direct gradients in the physical coordinates were tested on complete, incomplete and symmetric networks. In the auxiliary Lean check the comparison of length bounds was formulated over the integers to avoid ambiguity from truncated subtraction. The final proof does not rely on machine verification of the analytic argument. See [audit](review.md) and [record](trace.jsonl).
