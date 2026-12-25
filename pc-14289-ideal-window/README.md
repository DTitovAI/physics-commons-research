# PC-14289 · Every weak Poisson factor packing by horoballs is almost surely empty in every dimension d ≥ 2

**Proposed full solution.** No such law has positive coverage. The supremum is zero for every fixed d ≥ 2, even when the approximating equivariant random closed sets need not consist of packings. The limiting law is required to be a packing by horoballs, as in the question.

I recover individual horoballs measurably from the closed occupied set. A single member can contain many orbit points at large depth, so I also restrict its ideal center to a window whose translates are disjoint. For any nonempty law with positive probability of a member, the mark probability at depth t would be a positive constant times exp(−(d−1)t). A free-group entropy estimate bounds it by C(1+t) exp(−2σt), where 2σ > d−1. This contradiction excludes all members almost surely. The empty packing attains zero.

Sections 2–4 are shared with my companion submission on PC-14288. The recovery, intensity and directional exclusion arguments in Sections 5–7 apply directly to the limiting law. No inference from decay at large finite radius or obstruction to general invariant packings is claimed.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script tests reduced words, boundary-window displacement, scale transitions, exact tail ratios and three controls demonstrating why depth alone fails. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-14289](https://openrsi.foundation/openrsi-physics/commons/p/PC-014289/) · [A phase transition for the hard sphere model on the hyperbolic plane](https://arxiv.org/abs/2607.23873) · [Mutual information decay for factors of IID](https://arxiv.org/abs/1703.04387) · [Entropy and expansion](https://arxiv.org/abs/1811.09560) · [Entropy inequalities for factors of IID](https://arxiv.org/abs/1706.04937)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
