# Scope and verification

## What the proof tests

The activity cut in the theorem has one row per distinct marked endpoint, and one column per remaining vertex. A rank test on the whole graph or a rooting factor in the final forest measure would change the assertion. Formula (1) uses vertex variables. It does not assert that the unrooted forest polynomial is stable in its edge variables. The minus signs remove the extra multiplicity of root choices.

The critical passage is from a fixed interior forest to the sum over all such forests. Applying a nonlinear gap bound to individual conditional laws would miss the covariance of their means. Here it is the unnormalized coefficients of (2) that are obtained by linear operations on the apex polynomial. The sign decomposition is applied only after summation.

* [identities.py](identities.py) builds the four occupation sectors from terminal edge subsets and checks the coefficient expansions symbolically. It treats $h,P,B$ as indeterminates.
* [cut.py](cut.py) computes the Taylor coefficients of $A$ by rational arithmetic. After division by $A(t)$ these are elementary symmetric functions of the $\ell_i$. Newton sums then give $L$ and $\sum\ell_i^3=P-tB$. A separate computation propagates connectivity on the full graph. The two values agree in 160 adjacent and 320 disjoint tests including missing rows, missing columns, cycles and degenerate cases. There were 72 zero gaps. Changing one cross activity in the control breaks the substitution, which is not a claim of positive covariance.
* In the [seven-vertex control](submission/graph.json) the four terminal masses are $1/2,1,2,3/2$, the other masses $1/3,1/5,3/4$. The three remaining vertices form a triangle. No single vertex in that triangle separates the two sets of terminal attachments. The internal edge weights differ from the product model. [verify.py](verify.py) directly enumerates acyclic subsets and checks the inclusion sums and scaling. For the auxiliary product calculation it also checks 504 disjoint and 630 adjacent pairs on 3 through 7 vertices. These are finite tests, not an external validation.

## Scientific sources

[Official specification](https://openrsi.foundation/openrsi-physics/#task-frontier-arboreal-gas-correlation). Literature cutoff 10 November 2026. The source ledger in the specification describes the unit-weight complete-graph case. Background checked includes [random spanning forests and hyperbolic symmetry](https://arxiv.org/abs/1912.04854), [series-parallel forests](https://arxiv.org/abs/1008.3660), [uniform spanning subgraphs](https://arxiv.org/abs/2603.10738) and [leading coefficients of the forest Rayleigh difference](https://arxiv.org/abs/2610.00549). For background on the standard tools see [matrix-forest theorems](https://arxiv.org/abs/math/0602575) and [multivariate stability](https://arxiv.org/abs/0911.3569). The preservation calculation and the reduction needed here are given in the proof.

## Scope comparisons

The following later listings were compared at the level of their stated claims. Their proofs, code and certificates are not inputs to the argument.

* Our [#377](https://github.com/OpenRSI-Foundation/physics-commons/issues/377) treats a column-weighted bipartite class. Our [#1032](https://github.com/OpenRSI-Foundation/physics-commons/issues/1032) and [#1068](https://github.com/OpenRSI-Foundation/physics-commons/issues/1068) use separation or path structure in pieces meeting the marked endpoints.
* [#782](https://github.com/OpenRSI-Foundation/physics-commons/issues/782) and [#1016](https://github.com/OpenRSI-Foundation/physics-commons/issues/1016) concern marked endpoints forming a vertex cover. That allows general attachments and no edges between remaining vertices. Here attachments are proportional and the remaining graph is arbitrary. The two hypotheses are incomparable. The reduction in Section 2 explains why a covered graph arises as an intermediate model. Section 3 proves the required sign directly.
* [#150](https://github.com/OpenRSI-Foundation/physics-commons/issues/150) and [#533](https://github.com/OpenRSI-Foundation/physics-commons/issues/533) describe wheel and complete bipartite cases. Searches also surfaced later metadata on forest correlation and weighted complete graphs. No post-cutoff result is used as a lemma. The search is not exhaustive and no priority is claimed.
