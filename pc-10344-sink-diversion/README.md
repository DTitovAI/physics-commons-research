# PC-10344 · Sleeper-count monotonicity under sink diversion on every finite directed graph and a cycle criterion for strictness

**Proposed full solution.** Yes for every finite directed graph in the question, every positive sleep rate, and every threshold k. The comparison holds for any finite all-active start. The exact criterion for equality of the count laws uses the specified start with one active particle per nonsink vertex.

At a marked instruction, postponing a trial destination until it is the only active site prevents an existing sleeper there on reaching the mark. Forcing one jump gives a superharmonic inequality for each sleeper tail as a function of the destination, so the sink minimizes it. For the full start the law changes exactly when the original edge belongs to a directed cycle, in which case already the probability of retaining all n particles strictly decreases.

The proof permits loops and partial diversion of a transition probability. Repeated diversions give stochastic superadditivity for partitions with absorbing boundaries. The result concerns total counts and does not assert a general spatial comparison or solve the density conjecture.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Exact absorbing-chain tests cover 1,032 diversions on all 304 accessible three-nonsink loopless digraphs with uniform outgoing probabilities at unit sleep rate, plus individual marked comparisons on a weighted example with loops. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-10344](https://openrsi.foundation/openrsi-physics/commons/p/PC-010344/) · [N. Forien, arXiv:2502.02579v2](https://arxiv.org/abs/2502.02579v2) · [L. T. Rolla, arXiv:1906.05037](https://arxiv.org/abs/1906.05037) · [Johnson, Junge and Meisel](https://arxiv.org/abs/2609.31843)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
