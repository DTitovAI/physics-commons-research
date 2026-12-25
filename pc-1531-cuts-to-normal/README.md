# PC-1531 · Explicit logarithmic covariance decay and a law-dependent Kolmogorov rate for the monomer–dimer minimum

**Proposed full solution.** Whole problem. Both rates for all the laws in the question and all d ≥ 2, uniformly in the types of the two tested elements in the covariance bound.

For separation at least 2R in the stated regime, (7) bounds the absolute occupation covariance by O((log R)^(-1/2)) with constants depending on the dimension and the law. Equations (5), (9), (10) and (12) give an explicit Kolmogorov bound in n using the given density and its moments. It tends to zero for every law in the question and is O((log n)^(-1/6)) for standard Gaussian costs.

These are upper bounds. No optimal exponent or uniform rate over the space of laws is claimed. Unlike a worst-case boundary influence assertion, the estimate concerns the random optimization problem itself. The energy argument uses positivity of the density throughout the support interval.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Tests 29,573 score arrays, 561 pairs of scalar thresholds, the exceptional-path count, moment bounds, partitions and the polynomial smoothing step. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-1531](https://openrsi.foundation/openrsi-physics/commons/p/PC-001531/) · [Krishnan and Ray, Theorems 1.1, 1.4 and Section 7](https://arxiv.org/abs/2406.13089) · [Lam and Sen, discussion after Theorem 1.4](https://arxiv.org/abs/2511.18861) · [Kang and Liu, Theorems 1–2 and Corollary 1](https://arxiv.org/abs/2612.23299)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
