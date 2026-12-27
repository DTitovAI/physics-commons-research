# Internal proof audit · PC-12621

**Scope.** The question asks for the law of magnitudes conditional on a matched suffix and an early Hamming distance. Section 2 determines this law for each nonempty finite shell and any independent history weights. The fixed-dimension asymptotics in Sections 3–5 distinguish a fixed suffix, a growing common suffix and the way a pair is drawn. A different simultaneous growth of dimension and length may have different asymptotics.

**Attempts to break the argument**

* A zero history cannot be normalized. Its weight is zero in the finite formula, and no assertion is made on empty shells. The asymptotic theorem assumes nonzero histories. Rank-one sectors and deterministic rotations need not exhibit its strict inequality.
* Distance zero would give a vacuous separation from the diagonal. Section 4 compares one mismatch with a positive fraction of mismatches, at exactly matched recent bits. It does not assert monotonicity above half the early length. The loss of memory for growing suffixes averages their content.
* The propagator is reused. Independence enters through the distribution of record labels. Products between visits to the smaller sector are square and invertible under the stated conditions. In applying the projective theorem, conditioning on a calendar endpoint could bias the product. The chance of a hit is bounded below, the entire martingale tail is controlled, and the reversed list has the same conditional law. Right singular vectors are handled using adjoints. No estimate requiring a finite moment of inverse return matrices was invoked.
* A distribution over Hamming distances alone does not specify the distribution of pairs. The count mixture conditions on the full shell before taking limits. Central distance gives a log-singular mixing density and both biases approach one half. At bounded distance the count law concentrates on two backgrounds instead. The conditions needed for the latter quantum limit are explicit.
* For a numerical cross-check, direct summation over all pairs at length 9 and enumeration over every admissible mask at length 15 bypass the spectral method. Direct enumeration shares the same propagated vectors. The short-history outputs were also compared with propagation without intermediate normalization. Long-run Monte Carlo cannot prove convergence. The sign reversal in Section 6 has a separate exact derivation.

The [adjacent result](https://github.com/OpenRSI-Foundation/physics-commons/issues/4272) already shows a common-tail effect for growing dimensions under its own assumptions. The contribution here is the finite distribution formula, distance-dependent fixed-dimensional limits and sampling comparison. The audit is internal and does not certify scientific priority.

## Revision check

Finite conditional distributions for given dynamics and sampling, with qualitative long-history results at fixed dimension under explicit generic hypotheses. The asymptotic statements give neither a quantitative size of the early-distance effect nor a decay rate in the matched length $m$. They do not determine dependence on $D$, coupling or time step, or establish the more pronounced trend at larger $D$ in [Strasberg et al., Section V, Fig. 5](https://arxiv.org/abs/2601.19703).
