# PC-1528 · A finite cut estimate and the periodic monomer–dimer limit for all nonatomic costs, without moments

**Proposed full solution.** Whole problem. The joint periodic limit and measurability for Uniform(0,1) and for every nonatomic real law in all requested dimensions, along both odd and even periods.

The periodic laws converge to an i.i.d. environment and a matching measurable in that environment. Bound (5) controls the expected fraction of changed partners under deterministic cuts using only the boundary fraction, the concentration function and a truncated cost expectation. A uniformly shifted free cube therefore predicts a fixed partner with error tending to zero even for singular laws or infinite absolute mean.

Krishnan and Ray raised the nonatomic question. Kang and Liu already give relevant uniqueness results for integrable costs on bipartite limits, including the uniform setting. I claim no priority for that case. Please assess the moment-free finite estimate and periodic conclusion separately. I make no assertion of uniqueness among arbitrary infinite local minima.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Tests 29,573 score arrays, the two exchange signs, 320 comparisons on small tori, and a forced path with 64 internal full-only edges. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-1528](https://openrsi.foundation/openrsi-physics/commons/p/PC-001528/) · [Krishnan and Ray, Theorems 1.1, 1.4 and Section 7](https://arxiv.org/abs/2406.13089) · [Kang and Liu, Theorems 1–2 and Corollary 1](https://arxiv.org/abs/2612.23299)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
