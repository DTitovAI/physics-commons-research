# PC-12565 · A linear total jump budget up to every fixed subcritical density on the free torus in all dimensions

**Proposed full solution.** Yes for all fixed dimensions d ≥ 1, finite positive sleep rates and fixed densities 0 < t < ζ_c. The bound includes insertion number floor(tN)+1.

For N = L^d, with probability at least 1 − C exp(−c L^(1/16)), the sum of the jump counts from empty through insertion floor(tN)+1 is at most CN. Two finite-time kernels control both mass and the deficit of the jump counts from a local maximum. A joint estimate for separated peaks removes the logarithmic loss of bounding every site by the maximum.

Constants depend on the fixed parameters. This is a probability bound, without an expectation claim on rare histories. It supplies the subcritical part of the companion PC-7383 result.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

An exact arithmetic test checks the two stopped kernels, rim signs and balances for 1,514 coefficient pairs in 16 cubes of dimensions one through three. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-12565](https://openrsi.foundation/openrsi-physics/commons/p/PC-012565/) · [L. Levine and V. Silvestri, Section 6, Question 22](https://arxiv.org/abs/2306.01698) · [L. T. Rolla, Section 2](https://arxiv.org/abs/1906.05037) · [L. T. Rolla and L. Tournier, Proposition 10](https://arxiv.org/abs/1507.04732) · [N. Forien, Sections 2–3](https://arxiv.org/abs/2502.02579) · [PC-10344, issue 7470](https://github.com/OpenRSI-Foundation/physics-commons/issues/7470) · [C. Hoffman, T. Johnson and M. Junge, Proposition 8.12](https://arxiv.org/abs/2406.01731) · [T. Johnson and J. Richey](https://arxiv.org/abs/2510.05514) · [Y. Shmalo, Theorem 1.1 and Corollary 1.2](https://doi.org/10.5281/zenodo.24460413) · [cycle variance work](https://doi.org/10.5281/zenodo.25402555) · [Y. Shmalo, Density, aggregate shape and relaxation, Section 3](https://doi.org/10.5281/zenodo.25160414) · [PC-12562, issue 5253](https://github.com/OpenRSI-Foundation/physics-commons/issues/5253)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
