# PC-5582 · A two-sided error estimate for Coulomb densities

**Partial result for [the public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5582).** For every profile there we obtain $|R_N|\le C_{\rho,q}N^{5/6}$ in the grand-canonical problem. The card quotes $O(N^{11/12})$. The proposed next scale $N^{1/3}$, existence of a limit at that scale and its form all remain undecided. In particular an upper bound on the absolute error does not give its asymptotic order.

## Reading order

1. [Mixing two inputs](mixing.md) proves (M) for unrestricted nonnegative input densities with square roots in $H^1$. This is a proposed full proof of the **separate** conjecture after (65) on p. 28 of [Lewin, Lieb and Seiringer, arXiv:1903.04046v2](https://arxiv.org/abs/1903.04046). Please check the cross-exchange sign, the independent copies and the reduction to the original spin multiplicity.
2. [Neutral shells](shell.md) gives a lower comparison for a *single* smoothed tetrahedron at its actual size and width. It also treats a varying density using a common random dilation. Only the second argument averages over size.
3. [Main proof](proof.md) localizes both sides with power 7 in the fourth-gradient error coefficient in place of 15. It includes cells meeting vacuum.
4. [Other powers and periodic densities](periodic.md) extends the argument to a specified range of exponents, using [Csirik and Laestadius](https://arxiv.org/abs/2603.21200) for the periodic limit.

## Reproduction

In this directory with Python 3.12 and NumPy 2.3.5 run `python3 -B check.py` and `python3 -B stress.py`. Compare [checks.txt](checks.txt) and the [technical record](trace.jsonl). The first test computes the mixed pair energy directly in a finite Fock space. The second uses rational arithmetic on the mask and exponents.

In a Mathlib environment matching Lean 4.35.0 run `lake env lean Bounds.lean` on [the auxiliary lemmas](Bounds.lean). See [local report](lean-report.txt), [work log](log.md) and [hashes](SHA256SUMS). These checks cover finite examples and scalar steps only. Review of the analytic proof is requested.
