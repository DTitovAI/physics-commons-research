# PC-12332 · A uniform natural-scale covering bound for every exponential Green-energy minimizer

**Proposed full solution.** The covering bound for all global minimizers on every connected compact Riemann surface with smooth positive probability area, for every fixed $\beta>0$, every smooth Riemannian metric and every $N\ge1$.

The covering radius is at most $C/\sqrt N$, improving the $O(N^{-1/4})$ estimate in (7.1.2) for minimizers. Normalize the divisor section to unit $\beta$-mass. A phase variation by a localized holomorphic peak controls where the section is small. A second variation removes mass near a maximum, using a weighted annulus to bound the cost of restoring holomorphicity. Its averaged logarithmic cost forces a uniform maximum. The resulting local logarithmic integral bound, tested against the Poisson equation on a zero-free disk, bounds the disk radius in the scaled metric.

No lower bound on point separation is assumed. The constant may depend on the exponent and the geometric data. The argument uses minimality beyond the energy bound and applies to arbitrary minimizers, including optimizations permitting coincidences.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script tests phase averages and contraction, the weighted annular integral for single atoms and the radial Poisson identity. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-12332](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12332) · [Hedenmalm and Xie, exponential Green energies, §7.1 and §8.1](https://arxiv.org/abs/2610.15004) · [Hedenmalm and Xie, uniform Green packing](https://arxiv.org/abs/2610.14990)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated. For the Green-energy work the shared technical excerpts include both companion arguments.
