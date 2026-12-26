# PC-9324 · A sphere counterexample to Lyapunov spectrum preservation under limits of tidy perturbations

**Proposed full solution.** Whole problem. A counterexample to the universal assertion, already on a closed surface.

On the two-sphere, an ergodic adding-machine measure has exponents $(0,0)$ for the initial map and $(\lambda,-\lambda)$ with $\lambda\ge (116/128)\log 2$ after transport to the limit. Every step is tidy, the maps converge in $C^1$, and the cumulative conjugacies and their inverses converge uniformly. Each derivative word has identity return, while the growth of both half-products gives a lower bound for the limiting cocycle by averaging over all block offsets.

None found for PC-9324. Theorem 3 of Bonatti, Crovisier and Shinohara gives a hyperbolic adding-machine measure on a surface. Here we construct the entire tidy chain from a system with zero exponents.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009324/) · [Proof and sources](proof.md) · [Internal review](review.md).

The answer is negative. The argument uses the precise C¹ hypotheses of the question. The finite checks concern the matrix identities and block averaging. The annular interpolation, convergence and transported spectrum are established in the written proof.

Run python3 -I -B check.py in this folder for the [finite checks](check.py) with the Python 3 standard library. Compare with [checks.txt](checks.txt). The problem has no official checking program.

[Work log](log.md) · [Selected technical events](trace.jsonl) · [File checksums](SHA256SUMS).

Denis Titov, independent researcher. OpenAI Codex assisted with derivation, drafting and internal checks. Expert review is requested.
