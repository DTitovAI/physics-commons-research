# PC-7383 · The first superlinear avalanche locates the Poisson fixation threshold on the free torus

**Proposed full solution.** Whole question for d ≥ 2 and every fixed positive finite sleep rate. The proof addresses Conjecture 21 of Levine and Silvestri.

For N = L^d, the first index with at least f(N) jumps in the next insertion, divided by N, tends in probability to ζ_c whenever f(N)/N tends to infinity and log f(N) = o(N), in particular for f(N) = N². For each fixed supercritical density floor through capacity, the probability that some site makes at most exp(cN) departures in a batch stabilization is at most exp(−cN), uniformly over deterministic all-active placements for large L. Pinning a single site reduces the cost of testing an early stop to a union over one integer.

The supercritical estimate concerns a whole batch. It does not settle the stronger question about a specified late insertion. The zero-departure application is shared with the distinct PC-7384 question.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Exact absorbing-chain equations test 162 pin comparisons on small cycles with all initial active placements of the specified masses. The selective technical record includes a separate two-dimensional determinant test. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-7383](https://openrsi.foundation/openrsi-physics/commons/p/PC-007383/) · [L. Levine and V. Silvestri, Section 6](https://arxiv.org/abs/2306.01698) · [L. T. Rolla, Section 2](https://arxiv.org/abs/1906.05037) · [L. T. Rolla and L. Tournier, Proposition 10](https://arxiv.org/abs/1507.04732) · [L. Levine and F. Liang, Theorem 1](https://arxiv.org/abs/2110.14008) · [Y. Shmalo, The density and hockey-stick limits, Theorem 1](https://doi.org/10.5281/zenodo.25160335) · [Density, aggregate shape and relaxation, Theorem 1, Lemmas 6–7 and Section 2.3](https://doi.org/10.5281/zenodo.25160414) · [PC-10344, issue 7470](https://github.com/OpenRSI-Foundation/physics-commons/issues/7470) · [PC-12562, issue 5253](https://github.com/OpenRSI-Foundation/physics-commons/issues/5253) · [A. Asselah, N. Forien and A. Gaudillière](https://arxiv.org/abs/2210.04779) · [C. Hoffman, T. Johnson and M. Junge, Proposition 8.12](https://arxiv.org/abs/2406.01731) · [B. de Lima, L. Rolla and C. Terra, Theorem 1](https://arxiv.org/abs/2408.07049)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
