# Arbitrary rough tails above one and a cut-smallness regime

The argument at $\alpha=1$ also yields a uniform **constant** bound for arbitrary rough coefficients at every fixed $\alpha>1$ when the squared crossing strengths are small enough. This condition is independent of the regularity assumption in [regular.md](regular.md). We give a more general information-variance estimate which requires no smallness.

Take the hypotheses of [proof.md](proof.md), with fixed $\alpha>1$ and $\|h_{ij}\|\le J|i-j|^{-\alpha}$. On a given prefix split (4) into distances $r\in[R,2R)$, for dyadic $R\ge1$. At most $C R^2$ pairs per shell occur across a single cut, even on a long chain. Its Frobenius budget is $C J R^{1-\alpha}$ and its absolute coefficient budget is $C J R^{2-\alpha}$. The field covariance and information estimates are those of the full ground state throughout.

Apply (7) separately to each shell on the modular orbit and use the convolution from Section 5 with $B_R=16\log(2R)$. For the second derivative the bound on one shell is
$$
 C J\left[R^{1-\alpha}\log^2(2R)(1+\sqrt{M_2})
                    + R^{2-\alpha}(2R)^{-4}\right].
$$
We can subtract the constant energy of each shell at zero time, or simply bound its expectation using (7). Individual shell energies need not have either sign. Both dyadic series converge. Applying the gap **after** summation gives
$$
 V_K\le C_{\alpha,J}(1+\sqrt{M_2}),\qquad
 V_K\le C'_{\alpha,J}(1+S).
$$
The second assertion uses $\sqrt{M_2}\le S+\sqrt{V_K}$ and absorption. Both bounds also hold for an interval with two boundary points by doubling the shell count. For this assertion the two sides of a cut in Sections 2, 4 and 5 may be disconnected.

If the largest Schmidt probability at a cut is at least any fixed $p_*>0$, the contribution of that outcome gives $V_K\ge p_*(S+\log p)^2$ with $p\ge p_*$. Hence $S$ is uniformly bounded. In particular the branch argument of Section 3 proves the **area law** for all prefixes and therefore intervals whenever $f\le c_0(d,g,\gamma)$. For a nonempty concrete regime take $J(\sum_{r\ge1}r^{1-2\alpha})^{1/2}\le c_0$. The physical assumptions on the gap are retained.

Another consequence without smallness is a dichotomy along any sequence of cuts with $S\to\infty$. The largest probability must tend to zero, and $K/S$ tends to one in marginal probability by Chebyshev. This does not exclude such a sequence. In particular, $V_K=0$ for a perfectly flat nonzero Schmidt spectrum regardless of rank. Extending the small-cut argument to unrestricted rough interactions would require additional control of that rank or a different mechanism.
