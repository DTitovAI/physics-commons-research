# PC-7384 · Exponentially small total-variation diameter for one supercritical stabilization, including arbitrary piles

**Proposed full solution.** Whole PC-7384 question. All dimensions d ≥ 1, every fixed positive finite sleep rate and every fixed floor ζ above ζ_c through 1. The supremum includes arbitrary all-active initial multiplicities of the same total mass m between ζN and N.

The total variation distance between the two full final laws is at most exp(−cN) for all sufficiently large L. If the common background misses a target, killing there loses no mass, which has exponentially small probability by a punctured-torus comparison. A deferred marked site then gives the comparison even when several particles start together.

This is a separate consequence for the distribution of the final configuration. It needs only the above-threshold estimate and does not settle the subcritical wake-chain question in PC-12566.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Full finite-state laws on cycles give 163 marked-location checks, including 89 with repeated background sites. The selective technical record includes a stopped-coupling test. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-7384](https://openrsi.foundation/openrsi-physics/commons/p/PC-007384/) · [L. Levine and V. Silvestri, Section 7, Conjecture 24](https://arxiv.org/abs/2306.01698) · [Feng-Yuan Kuang, PC-12566, issue 5368](https://github.com/OpenRSI-Foundation/physics-commons/issues/5368) · [his v1 proof, Section 1, equations (2)–(3)](https://github.com/fykuang02/PC-12566/blob/v1/README.md) · [Y. Shmalo, wired cube limit](https://doi.org/10.5281/zenodo.25160335) · [Y. Shmalo, volume tails and determinant transfer](https://doi.org/10.5281/zenodo.25160414) · [L. T. Rolla, Section 2](https://arxiv.org/abs/1906.05037) · [L. Levine and F. Liang, Theorem 1](https://arxiv.org/abs/2110.14008) · [C. Hoffman, T. Johnson and M. Junge](https://arxiv.org/abs/2406.01731) · [Forien and Gaudillière](https://arxiv.org/abs/2203.02476) · [Asselah, Forien and Gaudillière](https://arxiv.org/abs/2210.04779) · [de Lima, Rolla and Terra](https://arxiv.org/abs/2408.07049)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
