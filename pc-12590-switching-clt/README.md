# PC-12590 · An annealed matching CLT for all atomless nonnegative weight laws with finite positive variance

**Proposed full solution.** Whole question. Uniform weights and every fixed continuous nonnegative weight law with finite positive variance, for every stated graphical sequence. Both graph and weights enter the mean and variance.

I obtain variance of order n and convergence of the standardized optimum to the standard normal, without convergence of the empirical degree frequencies. Two support reflections extend the tree message comparison to atomless laws with gaps. A covariance identity requires only local approximation of a single increment. Transporting proposals through common updates controls its averaged product. Joint factorial moments then permit conditioning on simplicity.

Jing, Lam and Sen prove the exponential case. The tree argument adapts the comparison of Kang and Liu at zero monomer weight. The proof uses only a second moment for the fluctuations, and makes no assertion of a uniform rate or a limiting variance coefficient.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Tests 658 forced prescriptions, 10,800 transports, five covariance horizons, 768 insertion gain identities and reflection arithmetic. Finite checks use discrete marks to verify algebraic identities. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-12590](https://openrsi.foundation/openrsi-physics/commons/p/PC-012590/) · [Jing, Lam and Sen, Theorem 1.1 and following paragraph](https://arxiv.org/abs/2609.39219) · [Lam and Sen on correlation decay](https://arxiv.org/abs/2511.18861) · [Kang and Liu, Theorem 1, Section 5.2 and Appendix B](https://arxiv.org/abs/2603.19003) · [Kang and Liu, Theorems 1 and 2 on bipartite graphs](https://arxiv.org/abs/2612.23299)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
