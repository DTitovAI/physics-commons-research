# A logarithmic entropy bound at the Kac boundary

Denis Titov (Independent researcher) · PC-3765

## 1. Result

Consider a chain of $n\ge2$ spins of fixed local dimension $d$, with Hermitian one- and two-site Hamiltonian, unique ground vector $\Omega$, gap at least $\gamma>0$, and
$$
             \sup_i\sum_{Z\ni i}\|h_Z\|\le g.
$$
For a prefix cut $A|B$ use $f_A^2=\sum_{i\in A,j\in B}\|h_{ij}\|^2$ and $f=\max_A f_A$. Logs are natural. Constants below depend only on $d,g,\gamma$ unless otherwise stated.

**Theorem.** There is a constant $c_0>0$ such that for $f\le c_0$ every prefix has largest Schmidt probability $p_A\ge1-C f_A^2$ and
$$
 S_A\le C\left(f_A^2+ f_A\,[1+f_A\log^2(2n)]\right).             \tag{1}
$$
In particular the [PC-3765](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3765) assumptions with $\alpha=1$ give
$$
                 S_I=O(\log(2n))
$$
uniformly on **every contiguous interval**. Indeed $g$ is uniformly bounded, at most $r$ pairs of length $r$ cross a prefix cut and hence
$$
 f^2\le \frac{J^2\sum_{r<n} r/r^2}{(\sum_{r<n}1/r)^2}
      =\frac{J^2}{\sum_{r<n}1/r}.
$$
Thus the required smallness holds eventually with no small-coupling restriction. The finite initial segment is absorbed in the constant. For an interior interval apply purity and subadditivity to its prefix and suffix complement. This excludes every positive power of $n$, even with fixed logarithmic corrections, at the endpoint. It gives an upper bound, with no claim that logarithmic growth is attained.

The general proof below treats noncommuting spins, arbitrary signs, inhomogeneity and frustration. [regular.md](regular.md) gives a separate result for $1<\alpha\le2$ with additional structure. [scales.md](scales.md) separately treats arbitrary rough tails above one under cut-smallness and gives an unconditional information-variance bound there. These results have different hypotheses.

## 2. Linear fields, including exponential concentration

Shift the ground energy to zero. For Hermitian $O$,
$$
 \gamma\operatorname{Var}_\Omega O\le
 \langle O H O\rangle=\tfrac12\langle[O,[H,O]]\rangle .           \tag{2}
$$
For $M=\sum_i u_i X_i$ with one centered Hermitian single-site observable per site, $\|X_i\|\le2$, and real $\sum_i u_i^2\le1$, the double commutator norm is at most $Cg$. Expand it over $Z$ and use $(\sum_{i\in Z}|u_i|)^2\le2\sum_{i\in Z}u_i^2$. Thus the covariance of the list is bounded in operator norm.

We also need, for fixed small $\lambda>0$,
$$
                      \langle e^{\pm\lambda M}\rangle\le C.       \tag{3}
$$
Let $F=e^{tM/2}$. Since different sites commute, $F^{-1}[F,[h_Z,F]]F^{-1}=2h_Z-Fh_ZF^{-1}-F^{-1}h_ZF$. Only the part of $M$ on $Z$ enters. The linear terms cancel, so its norm is at most $Ct^2\|h_Z\|\sum_{i\in Z}u_i^2$ for $|t|\le1$, by the exponential series. Apply (2) and obtain, for $m(t)=\langle e^{tM}\rangle$,
$$
             (1-C_1 t^2)m(t)\le m(t/2)^2 .
$$
Take logarithms at $C_1 t^2\le1/2$ and iterate. The quadratic errors sum to $O(t^2)$, while $2^k\log m(t/2^k)\to0$ by centering in each finite system. This proves (3). The same conclusions hold on either reduced state.

At each site choose a Hermitian Hilbert–Schmidt orthonormal basis and center each element by its ground mean. Expand the crossing terms and separate all one-side terms and constants. The remaining interaction is a fixed number (at most $d^4$) of matrices
$$
           V_{ab}=\sum_{i\in A,j\in B}J^{ab}_{ij}X_i^a Y_j^b,
             \qquad \|J^{ab}\|_{\rm F}\le C_d f_A.             \tag{4}
$$
The coefficient estimate follows from Hilbert–Schmidt duality in fixed dimension. Each fixed basis pair is treated separately, so the $X_i^a$ mutually commute and the $Y_j^b$ mutually commute. No commutation between distinct types is used.

## 3. The leading probability cannot change branches

Write $\Omega=\sqrt p\,u v+\eta$ in Schmidt form with leading probability $p$, so that $\eta$ is supported off $u$ and off $v$ and $\|\eta\|^2=1-p$. The gap applied to $uv$ and $H\Omega=0$ give
$$
 \gamma\sqrt{p(1-p)}\le\|V\,uv\|\quad(p<1),                   \tag{5}
$$
where $V=\sum_{ab}V_{ab}$. Indeed $\sqrt p\,\gamma(1-p)\le\sqrt p\langle uv|H|uv\rangle=|\langle uv|V|\eta\rangle|$ since the one-side terms have zero matrix element. For each fixed type the column map $e_i\mapsto X_i u$ has norm at most $C/\sqrt p$. Its Gram quadratic form is bounded by $p^{-1}$ times the one in the marginal since $\rho_A\ge p|u\rangle\langle u|$. Use (2) and the real symmetric Gram matrix of commuting fields. The same holds on the right. Acting with the tensor product of these column maps on the vectorized matrix (4) gives
$$
                   p^3(1-p)\le C f_A^2 .                      \tag{6}
$$
A single cut could be on the small-$p$ branch. Start instead with the empty prefix. Upon adjoining one site, $p_{\rm next}\ge p_{\rm prev}/d$, by tracing over that site. If $p_{\rm prev}\ge1/2$, then $p_{\rm next}\ge1/(2d)$ and (6) forces $1-p_{\rm next}\le C(2d)^3 f_{\rm next}^2\le 1/2$ for $c_0$ sufficiently small. This proves the claimed bootstrap. On its own it would not give (1), since the remaining space has exponential dimension.

## 4. An entropy-dependent bound for the crossing energy

Let $\rho_A$ have positive eigenvalues $p_u$ and define $K=-\log\rho_A$ on its support, extended by zero on its kernel. Put $M_2=\operatorname{tr}\rho_A K^2$, $S=\operatorname{tr}\rho_A K$ and $V_K=M_2-S^2$. We prove for **every pure coupling** $\psi$ with the same two marginals that
$$
                |\langle\psi|V|\psi\rangle|\le C f_A(1+\sqrt{M_2}).           \tag{7}
$$
Fix a type pair in (4). On $B$ measure an orthonormal joint eigenbasis of the $Y_j$, refining degeneracies. Write $y$ for the vector of observed eigenvalues and $\xi_y$ for the normalized conditional state on $A$ (retain the full outcome as index). Thus $\mathbb E|\xi_y\rangle\langle\xi_y|=\rho_A$. Let $m_i(y)=\langle\xi_y|X_i|\xi_y\rangle$. For every real unit vector $w$ the variational bound for relative entropy and (3) give
$$
 \lambda w\cdot m(y)\le \langle\xi_y|K|\xi_y\rangle+
             \log\operatorname{tr}\rho_A e^{\lambda\sum w_i X_i}
 \le \langle\xi_y|K|\xi_y\rangle+C.
$$
For clarity, measure the field in both states. The classical exponential tilt bound follows by nonnegativity of relative entropy to the tilted distribution. The relative entropy of the measured distributions is no larger than $D(|\xi_y\rangle\langle\xi_y|\Vert\rho_A)$ by data processing, equal to the displayed expectation of $K$ for every outcome of nonzero probability. This avoids taking a log on the kernel. Optimize $w$ separately for each outcome and use $\langle K\rangle_\xi^2\le\langle K^2\rangle_\xi$. Hence $\mathbb E\|m\|^2\le C(1+M_2)$. Also $\mathbb E\|J^{ab}y\|^2\le C\|J^{ab}\|_{\rm F}^2$ by (2), since the marginal on $B$ has not changed. The expectation of (4) equals $\mathbb E[m^T J^{ab}y]$. Cauchy–Schwarz and the fixed number of types give (7).

## 5. Recovering the information variance

Consider $E(t)=\langle e^{itK}\Omega|H|e^{itK}\Omega\rangle$. Both marginals are fixed, so $0\le E(t)\le C f_A(1+\sqrt{M_2})$ by (7) and $E(0)=0$. Also $E''(0)=2\langle K H K\rangle\ge2\gamma V_K$. The frequencies are differences of Schmidt informations, potentially much larger than $\log n$. The following cutoff justifies differentiating the energy estimate.

Choose a real even smooth bump $\chi$ equal to one on $[-1,1]$, supported in $[-2,2]$, and let $k$ be its inverse Fourier transform. Convolving with $B k(Bt)$ multiplies each frequency $\omega$ by $\chi(\omega/B)$. The second derivative of the convolution is at most $B^2\|k''\|_1\sup|E|$. For one crossing product $X_iY_j$ the discarded derivative has absolute value at most
$$
 C\sum_{|\log(p_u/p_v)|>B} \sqrt{p_up_v}
       \log^2(p_u/p_v)|(X_i)_{uv}(Y_j)_{uv}|
       \le C'e^{-B/4}.
$$
Indeed $\sqrt{p_up_v}=(p_u+p_v)/(2\cosh(\omega/2))$, and after extracting the exponential the weighted absolute matrix sum is bounded by row and column Cauchy–Schwarz and the single-site norms. Only the support enters. The absolute coefficient sum is $O(n)$ by the incident bound. With $B=12\log(2n)$,
$$
                 V_K\le C[1+f_A\log^2(2n)(1+\sqrt{M_2})].       \tag{8}
$$
This estimate does not need small $f$.

Finally the leading information $k_0=-\log p$ is $O(f_A^2)$ by Section 3. For $q=1-p$,
$$
                 S\le p k_0+\sqrt{q M_2},\qquad
                 S^2\le k_0^2\,2+2q M_2 .
$$
Reduce $c_0$ so $q\le1/4$. Thus $M_2\le2V_K+4k_0^2$. From (8), $\sqrt{M_2}\le C(1+f_A\log^2(2n))$ by a scalar quadratic inequality. Substitution proves (1).

The critical steps are the passage through **all prefixes** in (6) and estimating the entire modular orbit before taking a second derivative. Bounding each edge separately before (7) would instead involve an absolute sum of row norms.
