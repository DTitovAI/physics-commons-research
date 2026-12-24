# PC-2447 · Exact tests on the microscopic profile for finite Vlasov radius and a sharp criterion for what the cutoff alone forces

**Proposed full solution.** For each of the three isotropic systems, which pairs of microscopic profile and central depth give finite spatial radius and finite total mass? Which profiles work for every positive depth?

For Newtonian and relativistic Vlasov–Poisson and for Einstein–Vlasov, a fixed countable family of finite strict affine tests on one-dimensional moments of the microscopic profile gives exactly the successful central depths as a union of rational intervals. Formula (4) characterizes all profiles that work at every positive depth by finite covers of $[1/j,j]$ for each positive integer $j$. The tests contain no unknown solution. Strict separation before a finite boundary proves completeness of the list.

There is a second, structural criterion. At any fixed positive physical depth, agreement with the profile sufficiently close to the cutoff forces compactness for every continuation exactly when $\int_{0+}\phi(\eta)\eta^{-5/2}\,d\eta$ diverges. If it converges, two continuations agreeing there can have the same central depth, one of finite radius and the other of infinite radius with finite mass. The proof matches a shifted core to a finite-mass exterior.

The exact general criterion is countable. A successful test is finite, but search need not terminate on a negative input. The cutoff integral has the different quantifier “every continuation”. Section 4 handles the unit rest energy in relativistic Vlasov–Poisson, the vacuum case and the separate literal first zero of the raw potential in the question.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

A rational example passes the inequalities for the three models with the same 11 cells. A separate Newtonian example has finite mass and infinite radius. The equivalence and matching theorem are analytic. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-2447](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2447) · [Rein, before Proposition 3.1](https://arxiv.org/pdf/2305.02098#page=15) · [Ramming and Rein, §§1–4](https://arxiv.org/abs/1203.2590) · [RVP energy convention, §2.1.2](https://arxiv.org/pdf/1203.2590#page=9)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes selected original Codex tool calls and their outputs for the initial proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. Omissions within extracts are marked.
