# PC-7377 · A finite whole-line odometer and sleeper discrepancy bound for deterministic sources, with the filled-region quadrature limit

**Proposed full solution.** Whole problem under the finite-volume convention for the quadrature domain. The proposed contribution is the quantitative whole-line theorem. The answer in dimensions at least two uses two existing preprint results.

On the line, for each deterministic input of mass and range O(n), (2)–(3) in the proof bound the maximum jump-count error and the cumulative sleeper discrepancy relative to the obstacle output of that very input. At each fixed positive tolerance on the respective scales n² and n, failure is exponentially small in n. For every bounded open starting region with null boundary this gives almost sure weak convergence on common stacks through all vanishing meshes to the quadrature output at the point-source density.

For d ≥ 2 the conclusion is already in Shmalo, Density, aggregate shape and relaxation, Theorems 2–3 assuming (C), with (C) supplied by his cube-density Theorem 1. His Proposition 8 gives a related killed weak and L¹ result. Please assess the finite whole-line comparison separately from these results. The line proof uses HJJ interval tails directly. The proposed result makes no assertion of microscopic convergence.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Checks exact identities on 160 small trajectories, 408 visited vacant sites and 16,807 signed excursion arrays. The test density is illustrative. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-7377](https://openrsi.foundation/openrsi-physics/commons/p/PC-007377/) · [Levine and Silvestri, §3, Conjecture 6](https://arxiv.org/abs/2306.01698) · [Hoffman, Johnson and Junge, Theorem 1.1, Theorem 8.4, Proposition 8.5, Corollary 8.9](https://arxiv.org/abs/2406.01731) · [Levine and Liang, Theorem 1](https://arxiv.org/abs/2110.14008) · [Rolla, stack representation](https://arxiv.org/abs/1906.05037) · [The density and hockey-stick limits for activated random walk on lattice cubes](https://doi.org/10.5281/zenodo.25160335) · [Density, aggregate shape and relaxation for activated random walk](https://doi.org/10.5281/zenodo.25160414) · [PC-11499, earlier contribution on vacancy](https://github.com/OpenRSI-Foundation/physics-commons/issues/7544) · [Levine and Peres, divisible sandpile and IDLA background](https://lionellevine.github.io/scalinglimit.pdf)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
