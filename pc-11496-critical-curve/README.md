# PC-11496 · A terminating algorithm for the critical density of symmetric activated random walk on the line

**Partial result.** The requested explicit formula or closed equation remains open.

For a computable sleep rate $\lambda>0$ and any rational tolerance $\epsilon>0$, the algorithm terminates with rational bounds $L\le\zeta_c(\lambda)\le U$ satisfying $U-L<\epsilon$. Jumps are symmetric to the nearest neighbours at total rate one. The proof also gives a finite cover of the curve by certified intervals of the requested vertical width, using the parameter $p=\lambda/(1+\lambda)$.

The input for each bound is the law of the final sleeper count in a finite interval started with one active particle per site, with particles killed on exit. For the lower bound we use Forien's comparison with a separating site. For the upper bound we cut a long interval into equal blocks and apply Shmalo's determinant comparison to an exponential moment. The density and upper deviation results of Hoffman, Johnson and Junge ensure that the two bounds meet in the limit. The stopping rule uses only the certified width and requires no numerical value for the deviation constants.

For $\lambda=1/10$ a four-site calculation gives $0.125<\zeta_c<0.52$. The algorithm may be very expensive. The finite checks illustrate the bounds and do not establish convergence. The argument uses recent preprints. No benchmark score is requested.

The technical record preserves the original development steps. This revision supersedes the scope claimed in earlier drafts.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Two legal orders, 20 absorbing laws, determinant and no-exit identities, and 340 atom comparisons are checked in rational arithmetic. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-11496](https://openrsi.foundation/openrsi-physics/commons/p/PC-011496/) · [Dickman, Rolla and Sidoravicius](https://arxiv.org/abs/0910.2725) · [Levine and Liang](https://arxiv.org/abs/2110.14008) · [Hoffman, Johnson and Junge](https://arxiv.org/abs/2406.01731) · [Forien](https://arxiv.org/abs/2502.02579v2) · [determinant comparison](https://doi.org/10.5281/zenodo.24995811) · [high sleep rate](https://raw.githubusercontent.com/yspennstate/critical-density-activated-random-walk-high-sleep-rate/7b6f42d61c9e8d01ee2b0618bf958ccccbb3400d/paper/main.pdf) · [Asselah, Rolla and Schapira](https://alea.impa.br/articles/v19/19-17.pdf) · [Taggi](https://arxiv.org/abs/2003.00932) · [#7470](https://github.com/OpenRSI-Foundation/physics-commons/issues/7470) · [#7518](https://github.com/OpenRSI-Foundation/physics-commons/issues/7518)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
