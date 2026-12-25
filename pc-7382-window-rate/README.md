# PC-7382 · Volume-exponential incompressibility of the wired sleeper law and a matching full-window rate

**Proposed full solution.** The upper tail in all dimensions for every fixed threshold above the limiting stationary density, under the two limits in the question. The local limit is understood as common along increasing box exhaustions, as in the source formulation of the law in Conjectures 13 and 20. Existence of this law is not claimed.

For every t above the limiting density there is c > 0 such that a cube of side L in the bulk contains at least t L^d sleepers with probability at most exp(-c L^d) for every L. For t at most one the isolated negative log probability per unit volume converges to a positive infimum I(t). The bulk lower limit of that cost is at least I(t) in dimension two and higher, and at least I(t)/2 on the line. At full occupancy the bulk cost converges to I(1) in dimension two and higher. The proof uses logarithmic resistance for sparse planar windows and a reverse comparison at full occupancy.

Shmalo already treated the line and densities near one. The general qualitative inequality combines his determinant and concentration methods. The extra results concern rate preservation in the plane, the isolated infimum formula and equality at full occupancy. A single centered subsequence in recurrent dimensions would not suffice for the moving-window argument. The proof also treats spatially averaged limits.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks exact absorption laws on small paths and a square, including all proper nonempty windows, cut comparisons and the full-window lower bound. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-7382](https://openrsi.foundation/openrsi-physics/commons/p/PC-007382/) · [Levine and Silvestri, Sections 5.2 and 5.5, Conjectures 13 and 20](https://arxiv.org/abs/2306.01698) · [Levine and Liang, Section 2](https://arxiv.org/abs/2110.14008) · [Rolla, Section 2](https://arxiv.org/abs/1906.05037) · [Hoffman, Johnson and Junge, Section 8](https://arxiv.org/abs/2406.01731) · [Johnson, Junge and Meisel, Theorem 1.1](https://arxiv.org/abs/2609.31843) · [A determinant comparison, Theorem 1.1, Lemmas 4.3 and 5.3, Propositions 4.2, 4.4, 5.4 and 6.5](https://doi.org/10.5281/zenodo.24995811) · [Density, aggregate shape and relaxation, Lemmas 6–7 and Section 2.3](https://doi.org/10.5281/zenodo.25160414) · [Mixing on cubes and conditional cutoff, Lemmas 8–9](https://doi.org/10.5281/zenodo.25498339) · [The density and hockey-stick limits, Theorem 1](https://doi.org/10.5281/zenodo.25160335) · [PC-10344, one-edge comparison](https://github.com/DTitovAI/physics-commons-research/blob/e6b451a40507bad70b1f1c0f80cefc2831b76c2b/pc-10344-sink-diversion/proof.md) · [PC-10347, moving-window observation](https://github.com/OpenRSI-Foundation/physics-commons/issues/3081) · [PC-643, related finite-square estimates](https://github.com/OpenRSI-Foundation/physics-commons/issues/4070)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
