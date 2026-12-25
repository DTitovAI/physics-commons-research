# PC-11496 · A computable critical-density equation for symmetric ARW on the line with certified two-sided stopping

**Proposed full solution.** The closed-equation alternative for the Poisson threshold at every finite positive sleep rate on the symmetric line, including a terminating procedure for arbitrary accuracy.

Let C_n be the generating polynomial of the final sleeper count on a killed interval of n sites started with one active per site. The critical mean is both the supremum of C_n'(1)/(n+1) and the infimum over n,k >= 1 of log((n+1) C_n(1+1/k)) / (n log(1+1/k)), clipped above at 1. Equation (2) has this single root. Cutting a long interval into identical blocks and using Shmalo’s determinant comparison gives the upper certificate. The fixed upper deviation of Hoffman, Johnson and Junge proves termination without its unknown constants. Rational tests give rigorous enclosures, including a finite cover of the entire compactified curve for any tolerance.

The equation uses explicit finite chains and can be very expensive. The four-site example at rate 1/10 certifies 0.125 < critical mean < 0.52. No sharp numerical record or elementary expression is claimed. Recent preprints are used. No frozen benchmark score is requested.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Two legal orders, 20 absorbing laws, determinant and no-exit identities, and 340 atom comparisons are checked in rational arithmetic. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-11496](https://openrsi.foundation/openrsi-physics/commons/p/PC-011496/) · [Dickman, Rolla and Sidoravicius](https://arxiv.org/abs/0910.2725) · [Levine and Liang](https://arxiv.org/abs/2110.14008) · [Hoffman, Johnson and Junge](https://arxiv.org/abs/2406.01731) · [Forien](https://arxiv.org/abs/2502.02579v2) · [determinant comparison](https://doi.org/10.5281/zenodo.24995811) · [high sleep rate](https://raw.githubusercontent.com/yspennstate/critical-density-activated-random-walk-high-sleep-rate/7b6f42d61c9e8d01ee2b0618bf958ccccbb3400d/paper/main.pdf) · [Asselah, Rolla and Schapira](https://alea.impa.br/articles/v19/19-17.pdf) · [Taggi](https://arxiv.org/abs/2003.00932) · [#7470](https://github.com/OpenRSI-Foundation/physics-commons/issues/7470) · [#7518](https://github.com/OpenRSI-Foundation/physics-commons/issues/7518)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
