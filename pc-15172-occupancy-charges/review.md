# Literature comparison and internal review

## Scope and prior results

[PC-15172](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15172) concerns one common fugacity for every vertex of every finite simple graph. The main addition here is the universal sufficient interval through $6/\Delta$ and a separate local test valid at arbitrarily high fugacity. I did not find a proof of the full conjecture or these two sufficient conditions in the material examined. I request an independent comparison.

1. [Davies and Kang, The hard-core model in graph theory](https://arxiv.org/abs/2501.03379), Conjecture A, give the question. The regular-graph case is already available from standard occupancy estimates.
2. [Davies, Sandhu and Tan](https://arxiv.org/abs/2505.13396), Theorem 1.3, prove the degree-sequence lower bound in the small common-fugacity regime $3/(\Delta+1)^2$.
3. [Davies, Sandhu, Seo and Tan](https://arxiv.org/abs/2605.05149), Theorem 1, treat individual fugacities below $1/\Delta$, in particular common fugacity in that range. For common activity the upper threshold for the sufficient interval proved here is six times that reference value. This does not extend their specific unequal-fugacity denominator beyond its range.
4. [Lee and Seo](https://arxiv.org/abs/2602.02450), Section 5, discuss occupancy and the independence polynomial. [Sah, Sawhney, Stoner and Zhao](https://arxiv.org/abs/1805.04021) give bounds on the partition function of irregular graphs. An integrated inequality alone does not imply an inequality on logarithmic derivatives.
5. [Davies, Jenssen, Perkins and Roberts](https://arxiv.org/abs/1508.04675) study regular-graph extremal occupancy, and [Davies and Tan](https://arxiv.org/abs/2611.02483) study local occupancy and dynamics. Here the proof matches configurations across a single edge, with an extra sum over other edges to pay for failed insertions.

The [different-activities counterexample linked by the card](https://www.trureturing.org/research/davies-sandhu-seo-tan-2026-multivariate-occupancy-refutation/) concerns the vertex-wise denominator $1+(d_x+1)z_x$. Our corollary (14) uses $1+\sum_{v\in N[x]}z_v$. In a clique blow-up the latter denominator is forced by the actual copy degree.

## Attempts to refute the proof

* **Signs in (2).** Independently expand $\sum_v (w_v(d_v+1+1/\lambda)p_v-w_v)$, remove each unique occupied neighbor by swapping along the edge, and group remaining incidences at the blocked vertex. This uses common activity exactly at the swap. $K_{2,7}$ gives a negative local term within the theorem's range.
* **Are both orientations enough?** Section 6 exhibits an edge whose reverse term pays less than one fifth of the loss. This is a negative control against discarding the last part of (3).
* **Overlap in (3).** For a fixed orientation the reverse allocation is made once at most. Its remaining budget is split by the number of eligible recipients, including recipients which do not actually use it. A loss orientation cannot be a reserve. An earlier draft used a ratio with the wrong order for $D>A$ before capping the coefficient and choosing the recipients by actual weights. Equations (7) and (8) and the updated tests use the conservative bound in both orders.
* **Remainder law.** Given $x$ occupied and $v$ private, both closed neighborhoods are fixed. Privacy of $y$ then requires avoiding just its neighbors in the remainder. No independence between different privacy events is used. The reverse move inserts a pair with a unique second member recoverable from the output.
* **Reduction.** A shared neighbor removes a possible gain and also removes a possible extra occupied neighbor in the loss. Only the latter compensates for the breakpoint at $\delta=\ell$. The scalar loss is evaluated at the worst degree with $H$ held fixed, never with $B$ held fixed. The proof tests the continuum of $\ell$ by a quadratic minimum rather than a sampling grid.
* **Checks.** [check.py](check.py) uses fractions, a signed Taylor remainder, downward rounding and endpoint bounds on 26,250 closed cells. The subsequent 3,300 small graph/activity cases, including the empty graph and equality graphs, are separate diagnostics. [Bounds.lean](Bounds.lean) checks elementary auxiliary steps only. No formal verification of the graph counting or of the Python loops is claimed.

The restriction at large $\lambda\Delta$ comes from the cost of deleting extra neighbors and bounding each blocked insertion using only a worst-case degree. The constants are sufficient. No optimality or general counterexample is asserted.
