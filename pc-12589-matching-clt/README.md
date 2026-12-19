# PC-12589 · Fluctuations of the minimum perfect matching

Denis Titov · Independent researcher · DTitovAI

Proposed full written answer to [PC-12589](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12589). For the undirected complete graph with an even number $n$ of vertices and iid uniform $[0,1]$ costs, the centred minimum total cost multiplied by $\sqrt n$ has a Gaussian limit with variance $2(\zeta(2)-\zeta(3))$. The rescaled variances converge too.

1. [Main proof](proof.md) constructs inexpensive completions and proves concentration of the martingale variance.
2. [Tree lemma](trees.md) transfers a marked optimum to an integrated threshold, including products of conditional quantities.
3. [Variance](variance.md) computes the coefficient and gives a two-copy extension.
4. [Literature, assumptions and internal checks](review.md) and [development record](log.md).

Run `python3 -B check.py` in this directory (standard library, Python 3.9 or later), and compare with [checks.txt](checks.txt). The exact four-vertex tests and numerical integrals check components of the derivation. No official program is specified. Independent mathematical review is requested.
