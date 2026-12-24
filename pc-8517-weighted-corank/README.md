# PC-8517 · Sharp eventual Potts radii at fixed corank for real penalties and complex edge weights

**Proposed full solution.** Whole asymptotic question via a weighted extension. Eriksson already states the ordinary chromatic case. The proposed contribution is the sharp comparison in two edge-weight domains.

For all sufficiently large coranks k, the maximum of |q−1| for real Potts weights −1 ≤ v ≤ 0 is the chromatic radius of K(2,k+1), asymptotic to k/log k. For |1+v| ≤ 1 the maximum is the unique S > 3 satisfying (1+4/(S−3))^k = S, asymptotic to 4k/log k. It is attained by K(2,k) with one extra edge joining the two terminals and every core weight v = −2.

The proof credits Eriksson’s 20 December 2026 working paper for the unweighted theorem and the high-degree partition method. It extends local comparisons to complex multipliers and controls errors for arbitrarily small real weight changes. No priority is claimed for the unweighted limit. No explicit threshold in k or complete answer for PC-8518 is claimed.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The code tests colours, edge subsets and grouped expansions on 1,024 labelled edge masks, 4,096 incidence patterns, the candidate with an extra edge, disk equality and very small real deficits. These examples do not check an asymptotic threshold. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-8517](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8517) · [Brown, Hickman, Sokal and Wagner, Conjecture 6.4](https://arxiv.org/pdf/math/0012033#page=23) · [Eriksson, Theorem 1 and Sections 2–3](https://airr.science/papers/ARR-2026-5FDT2JYMVZ8R4BQ1/) · [Sokal, tree bound](https://arxiv.org/pdf/cond-mat/9904146#page=13) · [Sokal, multivariate Tutte polynomial](https://arxiv.org/abs/math/0503607) · [Le, Hexagon v2](https://hexagonmath.org/pdf/2612.06838v2)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The accompanying record is a partial selection of technical events and file snapshots with UTC times. Personal paths are removed. It is not a full session export.
