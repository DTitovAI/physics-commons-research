# PC-14288 · Exponential decay of weak Poisson packing density in every fixed dimension and sharp order r exp(−r) in the plane

**Proposed full solution.** Yes. In every fixed hyperbolic dimension d ≥ 2, the supremum over weak Poisson factor packings by balls of radius r tends to zero as r grows. The bound is uniform over these laws. This addresses Question 60 of Bowen, Michelen and Perkins.

For all sufficiently large real r I obtain c_d r exp(−(d−1)r) ≤ D_Pois(d,r) ≤ C_d (1+r) exp(−η_d r) with positive constants depending only on d. One can take η_2 = 1. I bound the probability of a mark whose translates of a finite tree are disjoint, using the entropy shared across each internal edge. Permutations of distance scales give a free orbit with strictly more than half the ambient exponential growth rate. In the plane a different tree from integral matrices gives the full rate. An exterior-volume bound for a weak Poisson Gibbs law yields the lower estimate.

Sections 2–4 are shared with my companion submission on PC-14289. Sections 5–7 treat finite balls, including the sharper planar estimate and the application of the Gibbs existence theorem. The upper bound does not require the Gibbs theorem. No exact leading constant or bound on unrestricted invariant packings is claimed.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks entropy coefficients, tree enumeration, coprime column witnesses, exact factorial gains and the hyperbolic midpoint formula on finite examples. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-14288](https://openrsi.foundation/openrsi-physics/commons/p/PC-014288/) · [A phase transition for the hard sphere model on the hyperbolic plane](https://arxiv.org/abs/2607.23873) · [Mutual information decay for factors of IID](https://arxiv.org/abs/1703.04387) · [Entropy and expansion](https://arxiv.org/abs/1811.09560) · [Entropy inequalities for factors of IID](https://arxiv.org/abs/1706.04937) · [Isomorphisms of Poisson systems over locally compact groups](https://arxiv.org/abs/2112.10267) · [On the hard sphere model and sphere packings in high dimensions](https://arxiv.org/abs/1707.00476) · [Finite Groups and Hyperbolic Manifolds](https://arxiv.org/abs/math/0406607) · [New Lower Bound on Ball Packing Density in High-Dimensional Hyperbolic Spaces](https://wrap.warwick.ac.uk/id/eprint/188834/7/rnae282.pdf)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
