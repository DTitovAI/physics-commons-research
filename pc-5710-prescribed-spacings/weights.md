# How to use the spectral statistics

The measured block of [Theorem 1](proof.md) can have arbitrary prescribed complex spacing ratios obtainable from a simple cloud. In a general block, information about the spectral edge can become predictive with explicit conditions on overlap weights. Here are quantitative versions and the link to [Theorem 2](sampling.md). All physical eigenvalues are used before any local unfolding.

## Observable coefficients

Set $X=(B-\operatorname{Tr}(B\rho)I)\rho$ in a stationary state $\rho$, and let $P_\lambda$ project to the generalized eigenspace of $\mathcal L$ by spectral calculus in the finite system. With $j$ below the largest Jordan length there, put
$$
 w_{\lambda j}=\operatorname{Tr} A(\mathcal L-\lambda I)^jP_\lambda X,\qquad
 C(t)=\sum_{\lambda,j} w_{\lambda j}t^j e^{\lambda t}/j!.
$$
All invariant blocks hit by the preparation and seen by the probe must be included. At a simple pole the coefficient is the product of the right mode readout and the left mode pairing with $X$, with biorthogonal normalization. For repeated semisimple poles use the whole projection. Centering removes a simple stationary term. Nonzero peripheral contributions cannot be discarded. These identities follow by block exponentiation as in [#2572](https://github.com/OpenRSI-Foundation/physics-commons/issues/2572).

## A sufficient edge transfer and a spacing estimate

First take diagonalizable blocks and list the $M$ simple modes in the diagnostic, including those of zero weight. For repeated poles the same argument can use aggregated weights and counts on distinct poles. Put $d_i=-\Re\lambda_i\ge0$ and write $w_i=w_{\lambda_i0}$. Suppose for some $q>1$
$$
 M^{1-1/q}\|w\|_{\ell^q}\le H
$$
uniformly in length. Let $F_n(u)$ be the fraction with $d_i\le u$. Then for every $u>0$
$$
 |C_n(t)|\le H\big(F_n(u)^{1-1/q}+e^{-ut}\big).
$$
Indeed apply Hölder on the edge and on all modes. If the empirical spectral measures converge weakly to a probability law assigning zero mass to the imaginary axis, then $\lim_{u\downarrow0}\limsup_{n\to\infty} F_n(u)=0$ by the closed-set bound. This and decay at each fixed size give uniform decay. For a uniform bound $F_n(u)\le L u^\alpha$ at positive $u$, use
$$
 |C_n(t)|\le H\left(\int_0^\infty q't e^{-q'tu} F_n(u)\,du\right)^{1/q'}
 \le H L^{1/q'}\Gamma(1+\alpha)^{1/q'}(q't)^{-\alpha/q'},\qquad q'=q/(q-1)
$$
by integrating the exponential tail. The conditions are samplewise. An ensemble claim requires the stated control in the corresponding probabilistic sense. A normalized spacing ratio distribution supplies neither the absolute edge nor the overlap hypothesis.

For a direct role of pair statistics take the sample $Q_{n,m}$ of Theorem 2 with order $m^2$. Define the ordered-pair cumulative measure
$$
 H_n(u,v)=\sum_{i\ne j}|w_i w_j|\,
 {\bf1}\{d_i+d_j\le u,\ |\lambda_i-\lambda_j|\le v\}.
$$
Under $|w_i|\le H/M$, this is bounded by $H^2$ times the ordinary count divided by $M^2$. The modulus of the sample kernel at $i,j$ is
$$
 [1+2(d_i+d_j)/m+|\lambda_i+\bar\lambda_j|^2/m^2]^{-m^2/2}
 \le K_m(d_i+d_j,|\lambda_i-\lambda_j|),
\quad K_m(u,v)=(1+2u/m+v^2/m^2)^{-m^2/2}.
$$
Consequently $Q_{n,m}$ differs from the diagonal sum $\sum_i |w_i|^2(1+2d_i/m)^{-m^2}$ by at most $\int K_m\,dH_n$ (integration against the point measure). If this bound tends to zero uniformly, vanishing of the diagonal sum uniformly is necessary and sufficient for uniform local decay by Theorem 2. For a coarser direct test, on $d_i+d_j>u$ use $K_m(u,0)$ and on the remaining pairs farther apart than $v$ use $K_m(0,v)$, paying at most $\|w\|_1^2$ in each case. The close-pair term costs at most $H_n(u,v)$. These bounds use actual pair distances throughout the observable sector. The complex phases in the exact test may be essential even if these unsigned inequalities fail.

The construction in Theorem 1 fails the uniform norm hypothesis for both endpoints, despite its empty slow edge. A growth bound on the residues is a sufficient route to prediction. The signed-pair criterion works without it and also with defective generators.
