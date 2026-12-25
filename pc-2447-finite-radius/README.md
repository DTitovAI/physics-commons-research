# PC-2447 · What the cutoff profile forces at fixed depth in three isotropic Vlasov models

**Partial result.** Theorem 2 concerns Newtonian and relativistic Vlasov–Poisson and Einstein–Vlasov. For any prescribed physical depth $k>0$, the cutoff behaviour forces finite radius for every continuation exactly when
$$
J=\int_{0+}\phi(\eta)\eta^{-5/2}\,d\eta=\infty .
$$
When $J$ is finite, for each such $k$ we construct two profiles agreeing with the prescribed profile on a common neighbourhood of zero. One produces a finite radius, the other an infinite radius. Both have finite total mass and a regular centre at depth $k$. The construction matches a translated compact core to a finite-mass exterior, then rescales to restore the exact cutoff profile.

Theorem 1 reformulates the positive cases by a countable search for finite certificates in linear moments. A successful certificate verifies a given pair. On a negative input the search need never terminate. Formula (4) restates the all-depth condition by countably many covering tests.

Theorem 2 quantifies over continuations. Convergence of $J$ does not decide the outcome for a specified full profile at a specified depth. In particular, Newtonian power profiles with exponent strictly between $3/2$ and $7/2$ have finite $J$ and finite radius at every positive depth. The general profile classification requested in PC-2447 remains open here. Section 4 distinguishes the physical radius in relativistic Vlasov–Poisson from a zero of the unshifted potential.

## Relation to earlier results

[Alarcón, García-Melián and Quaas, Theorem 1.1, p. 131](https://journals.sns.it/index.php/annaliscienze/article/download/448/438#page=3) gives the exterior supersolution criterion. For $N=3$ and $f=4\pi g$ it rules out an everywhere positive solution for both Poisson models when the density integral in (5) diverges. Our derivation relates the density integral to the microscopic profile and also treats the Einstein equations directly. [Qingyun Qian’s revised proof for #7059](https://github.com/QingyunQian/OpenProblemHunter/blob/feeb457596e328e4c5714440285e1d0ab21ae273/problems/PC-002447-result/proof.md) also gives the divergent implication for all three systems and a different family of certificates. We claim no priority for those conclusions. The additional step relative to both works is the construction for every convergent cutoff profile at each prescribed depth, with both outcomes and a regular centre.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

A rational example passes the inequalities for the three models with the same 11 cells. A separate Newtonian example has finite mass and infinite radius. The equivalence and matching theorem are analytic. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

S. Alarcón, J. García-Melián and A. Quaas, [Optimal Liouville theorems for supersolutions of elliptic equations with the Laplacian](https://doi.org/10.2422/2036-2145.201402_007), Ann. Sc. Norm. Super. Pisa Cl. Sci. (5) 16 (2016), 129–158, Theorem 1.1, p. 131.

[Physics Commons PC-2447](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2447) · [Rein, before Proposition 3.1](https://arxiv.org/pdf/2305.02098#page=15) · [Ramming and Rein, §§1–4](https://arxiv.org/abs/1203.2590) · [RVP energy convention, §2.1.2](https://arxiv.org/pdf/1203.2590#page=9)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The unchanged record covers the original submission. The revision is documented in [log.md](log.md). The record includes selected original Codex tool calls and their outputs for the initial proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. Omissions within extracts are marked.
