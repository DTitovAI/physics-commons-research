# Scope, prior work and internal checks

The target is the monomial question in [PC-13640](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13640), also posed in the [finite-graph challenge](https://github.com/QuantumBFS/quantum.harness/issues/250). [Herbst](https://arxiv.org/abs/2209.11850) treats the noninteracting rotor case. [Peled and Spinka](https://arxiv.org/abs/1708.00058) give context on monotonicity. I did not use an unrestricted interacting Griffiths inequality.

The closest input I found is [T. S. Tomar, version 5](https://doi.org/10.5281/zenodo.24652409). Sections 2 and 4 develop harmonic labels, two-terminal networks and positivity of minors for probing two individual edges. I use the same harmonic normalization. The relevant comparisons are with Theorems 1.1, 1.2 and 4.10. Those cover several geometries and include cases outside this submission. In the outerplanar part the weak dual in 4.10 is a path. My argument permits any branching there for distinct single bonds and their squares. The disjoint products on the perimeter may have arbitrarily many factors or powers. A hexagon with a central triangle is the first simple branching test. This comparison is with the cited version, without a claim of exhaustive novelty.

A previous [forest calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/1032) suggested separating the observed edges before testing the sign. No forest inequality is imported. In this problem the separator carries an infinite harmonic index. The new steps to check are the two scalar conditions (1), their preservation in (2)–(3), the adjacent-index squeeze (4) and the removal of passive subtrees **before** testing association.

## Attempts to invalidate the argument

* At zero coupling ratios can be undefined. The final inequality concerns continuous physical moments. Only those are passed to the zero-coupling limit.
* The two-point law in (3) degenerates at zero. Its variance coefficient is then zero, so the arbitrary value of the missing neighbor does not affect the identity. The truncated upper endpoint in (2) makes the outward derivative smaller.
* The direction of the transition on an oriented face matters. The matrix applied to a child column is the exponential $T_J=e^{JP}$ of a scalar times a stochastic matrix. In particular $T_J$ has row sum $e^J$. It is not being used as a normalized probability matrix. The root factor is $(n+1)^2$, once.
* Tests of a naive extension to an internal marked chord or to shared edges fail, as shown in [extensions.md](extensions.md). Neither failure is a negative covariance example.
* The [exact tests](checks.txt) use two independent finite moment calculations, but are internal. Review of the proof by a specialist is requested. Interactions on unrestricted augmented graphs and arbitrary overlapping products remain open.
