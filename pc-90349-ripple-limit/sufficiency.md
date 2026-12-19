# Feasible currents above the required missing bandwidth

Take $0<r<d$ with $H(r)<a=b-2\tau\log2$, and choose $H(r)<A<a$. All notation for the filtered currents, with $0<\rho<r$, is from [currents.md](currents.md).

## 1. An event uniform over windows

On events of probability tending to one, every subsequential local weak-star limit of the rescaled sign-modulated samples at **any** chosen integer origins has profile cost at most one. More precisely the step functions take value $Y_{j+i}$ on the cells centered at $i/\lambda$ of width $1/\lambda$, for any origin $j$. The claim allows choices depending on the sample.

For a fixed compactly supported continuous test $v$, the logarithmic moment generating function of $\lambda\int v Y^{\rm step}$ divided by $\lambda$ tends to $\int\Lambda(v)$ by a Riemann sum. Indeed eventual windows do not reuse an independent variable and sign changes preserve the uniform law. Exponential Markov and a union bound over $2N$ origins show that the supremum of $\int vY^{\rm step}-\int\Lambda(v)$ is at most $1+\epsilon$ with probability tending to one for every fixed $\epsilon>0$, since $\log N=\lambda$. Take a countable dense set of tests and a sufficiently slowly growing number of simultaneous constraints with slack decreasing to zero, by a diagonal choice. The entropy representation in [variational.md](variational.md) proves the assertion on these events. Local weak-star subsequences always exist by boundedness and separability.

## 2. A bounded correction

Choose a real even Schwartz kernel $P$ whose Fourier transform is one on $[-r-2s,r+2s]$ and supported strictly inside $(-d,d)$ for small $s>0$. Use a nonnegative Schwartz window $\psi$ of integral one with Fourier support in $[-s,s]$ as in the variational argument. Define an operator on real antiperiodic sequences of period $2N$ by
$$
 (\mathcal P z)_j=\lambda^{-1}\sum_{i\in\mathbb Z}P((j-i)/\lambda)z_i .
$$
It is symmetric for sums over one length-$N$ period of products, by evenness. Its output interpolates to a real polynomial as in (7), using the same series with the first argument $j/\lambda$ replaced by the continuous coordinate. Integrate the periodized series to get its Fourier coefficients, each multiplied by $\widehat P$ at the corresponding half-integer frequency in units $\lambda/N$. Its maximum sample norm is $O_P(\|z\|_\infty)$.

We claim a fixed $C$ suffices, on the events of Section 1 for all sufficiently large $N$, to find $\|z\|_\infty\le C$ such that $v=\mathcal P z$ satisfies
$$
 \widetilde U_j^\sigma+\sigma v_j\le A\qquad(j\bmod N,\ \sigma=\pm1). \tag{12}
$$
Suppose otherwise, along a subsequence with $C\to\infty$. Finite-dimensional separation of the bounded correction box image from the translated negative orthant yields nonnegative weights $p_j^\sigma$ summing to one over a period and both signs, with
$$
 \sum p_j^\sigma \widetilde U_j^\sigma-C\sum_{j\bmod N}|(\mathcal P m)_j|>A,\qquad m_j=p_j^+-p_j^-.
$$
Here $p_{j+N}^\sigma=p_j^{-\sigma}$, the natural sign extension. The penalty is the exact support function of the box. Since the scores have a common upper bound $B$, the last absolute sum tends to zero.

We detail the localization, since a gap can be lost by a sharp spatial cutoff. For each integer origin $j$ let $x_i=(i-j)/\lambda$, $\phi(x)=(1+x^2)^{-2}$ and
$$
 W_j=\sum_{i,\sigma}\psi(x_i)p_i^\sigma,\quad
 L_j=\sum_{i,\sigma}\phi(x_i)p_i^\sigma,\quad
 R_j=\sum_i\phi(x_i)|(\mathcal P m)_i|
$$
over the whole lifted line. Sample $j\bmod N$ proportionally to $W_j$, ignoring zero weights. Let $S_j$ be the $\psi p/W_j$ average of $\widetilde U$. Then
$$
 \mathbb E S_j>A,\qquad \mathbb E(L_j/W_j)=O(1),\qquad
 \mathbb E(R_j/W_j)=o(1).
$$
For the last two relations upper bounds suffice. Sum over origins first, using the sign-periodicity of the paired quantities and $\sum_l\psi(l/\lambda)\sim\lambda$, $\sum_l\phi(l/\lambda)=O(\lambda)$. The event $S_j\ge A'$ for any fixed $H(r)<A'<A$ has probability bounded below because $S_j\le B$. We can therefore choose an origin on it with $L_j/W_j$ bounded and $R_j/W_j\to0$.

Pass to vague limits $\nu_\sigma$ of the positive measures $\sum_i(p_i^\sigma/W_j)\delta_{x_i}$, and a profile limit $y$ of the samples there. The positive measures have uniformly bounded integral against $\phi$. Thus multiplying by $\psi$ gives tight convergence and total limiting mass one on location and sign. Write $\nu=\nu_+-\nu_-$. As a tempered distribution it satisfies $P*\nu=0$. In detail, the convolutions against the prelimit signed measures converge locally uniformly to $P*\nu$ by rapid decay, the $\phi$ bound and differentiation of the kernel. At $x_i$ their values are exactly $\lambda(\mathcal P m)_i/W_j$. The Riemann sums of the absolute values against $\phi$ on every compact interval tend to zero by the $R_j$ bound. This proves the identity. Therefore $\widehat\nu$ vanishes on $(-r-2s,r+2s)$ and $\mu=\psi\nu$ has gap at least $r$.

Discard all near defects at $|h|\le\zeta\lambda$ for fixed $0<\zeta<1$. This increases the scores and eventually includes all discounted terms. Truncate the tails beyond $R\lambda$ at cost $O_\rho(1/R)$. The retained sums converge uniformly on compact sets of centers to the corresponding truncated integrals with $k_\rho$, since on the fixed annulus the cell quadrature error tends uniformly to zero (bounded variation), and translations of the truncated kernel are compact in $L^1$ over compact center sets. Also $2H_L^{\rm har}-2\ell\to2\gamma_E$. Tightness for the windowed measures and the uniform upper bound allow passage to the average. Taking $R\to\infty$ and $\zeta\downarrow0$ gives
$$
 \sum_\sigma\int G_y^\rho(x,\sigma)\psi(x)\,d\nu_\sigma(x)\ge A'.
$$
Both signs at the same point are excluded by the one-sided limits in [variational.md](variational.md). More precisely finite average concentrates the two measures on disjoint sign sets. Hence $\|\mu\|_{\rm TV}=1$. Removing the filter in the average by the gap gives $H(r)\ge A'$, a contradiction. This proves (12).

## 3. Exact feasibility

Fix $v$ from (12). Increase $u$ continuously from zero to $t$, solving the invertible real systems
$$
 (A_\rho^T w)_j=1+u(-1)^j v_j .
$$
They start at unit currents and meet all required moments through $K_d$ by the frequency support. At a first contact with a trim limit set $\sigma=(-1)^j\operatorname{sgn}(w_j-1)$. Equations (7), (11) and (12) give
$$
 2\ell+b=\tau/t\le\tau/u
 \le2\ell+A-2\log2\,(w_j-1)+o(1)
 \le2\ell+A+2\tau\log2+o(1).
$$
The $O(u^2)$ error of (7) costs only $O(u)$ here. Since $A<a$, contact is impossible for large $N$. This proves the first implication in [the main proof](proof.md).
