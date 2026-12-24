# 4. Long thin rectangles and the scope of a neutral test

## Periodic-limit consequence of the rectangle estimate

Consider a subsequential local limit at fixed $b$ of three-dimensional periodic Wilson tori with all three periods tending to infinity. Use
$w(R,T)=\mathbb E\operatorname{ReTr} U_{R\times T}/N$ and $w(0,T)=w(R,0)=1$. Let $m=\min(R,T)$, $n=\max(R,T)$. Constants depend only on $N$. For large $b$ choose
$$
 a_b=\left\lfloor c\, b/\log(2+b)\right\rfloor
$$
with $c>0$ sufficiently small. Then $0<w(R,T)\le1$ for all positive integer sides, and
$$
 -\log w(R,T)\le
 \begin{cases}
 C n\log(2+m)/b & m\le a_b,\\
 C mn\log^2(2+b)/b^2 & m>a_b .
 \end{cases} \tag{13}
$$
Neither the existence of an area exponent nor a positive lower bound on one is assumed.

Indeed the open-line expansion in [part 2](2-rectangles.md) expresses the normalized rectangle at fixed transverse length, as a function of the other side, as a sum of nonnegative geometric terms. The zero-length value is one. Cauchy-Schwarz gives
$w(R,T)^2\le w(R,T-1)w(R,T+1)$
and similarly in $R$. These inequalities hold before the limit once the periods exceed the required lags. They pass to any indicated limit with no assumption of rotational invariance of that limit. For $m,n\le a_b$, (1) gives $1-w=D/(2N)\le C n\log(2+m)/b\le1/2$. Positivity propagates by the two log-convexity inequalities, first along one coordinate and then along the other. In each coordinate $k$, with the other held fixed, $-\log w(k)/k$ is nonincreasing. Thus when $m\le a_b$ extend the estimate at $n=a_b$ to arbitrary $n>a_b$ by the factor $n/a_b$. When both exceed $a_b$ extend the estimate at the square by $mn/a_b^2$. This proves (13), after absorbing the integer rounding in the constants. In particular the limsup of the normalized logarithmic cost per unit area as both sides grow is at most $C\log^2(2+b)/b^2$.

## Comparison for SU(2)

There is a two-sided consequence **using an additional earlier result**. The infinite-volume Gibbs-state estimate of [6645, part 3](https://github.com/DTitovAI/physics-commons-research/blob/9ad9f07281f3c142f88809443a0f171b10a0652c/pc-141-ym-c2-transverse-fillings/3-loops.md) uses $\beta=2b$ for SU(2). A periodic local limit satisfies the Wilson Gibbs specification, since integration in every fixed finite set conditional on its exterior uses a continuous finite-range kernel for all sufficiently large tori. Applying that estimate gives
$$
 -\log w(R,T)\ge\frac{2(R+T)}{2b}
 \left[\frac{3}{4\pi}\log\min\{m,(2b)^{2/7}\}-C_0\right].
$$
In particular, for all sufficiently large $b$, $m_0\le m\le a_b$ and every $n\ge m$, the logarithmic cost lies between positive constant multiples of $n\log(2+m)/b$. Indeed $m\le 2b$ makes the logarithm in the brackets at least $(2/7)\log m$, and the fixed $m_0$ can absorb the additive constant. Only this two-sided comparison invokes 6645. Estimates (1)–(13) do not depend on that earlier bound.

## Why dropping the charged trace does not finish YM-C4

The free vector in [part 1](1-seam.md) is center invariant. On a cylinder, replacing $Z_P(s)$ by $\operatorname{Tr}(P_0 T^s)$ leaves the free factors unchanged. If $p_0$ denotes this replacement, then $1+p_0=(1-\theta_{\ne0})(1+p)$. Its smallness alone does not control the ordinary trace term in the transverse enlargement of [6601, part 1](https://github.com/DTitovAI/physics-commons-research/blob/bacaf11391230fd2f0630803fa8375d856438906/pc-141-ym-c4-mixed-boundaries/1-test.md). For example a transfer with one invariant eigenvector of eigenvalue one, free vector equal to it, and one eigenvector of eigenvalue $z\in(0,1)$ in each nonzero charge has $p_0=0$ but $p=(N-1)z^s$. This only illustrates the missing algebraic inference.

In the Wilson system $P_0=N^{-1}\sum_{j=0}^{N-1}U^j$. Inserting the projection averages traces with center twists at a seam. A proof using these projected quantities would have to control the twisted terms produced on changing the transfer direction, or replace that enlargement argument. We have neither that comparison nor a bound on the required neutral plaquette correlations in every free-box limit. In particular (13) is a statement about periodic limits only.

## A separate conditional test using the neutral plaquette itself

Suppose the three ratios of 6601 do pass at $s$ with tolerance $\rho\le1/25$. Write $G_b(j)$ for the connected time correlation of a fixed real normalized spatial plaquette in a free-box limit. Using the spectral conclusion following (6) of [the earlier test](https://github.com/DTitovAI/physics-commons-research/blob/bacaf11391230fd2f0630803fa8375d856438906/pc-141-ym-c4-mixed-boundaries/1-test.md) and its [free-limit comparison](https://github.com/DTitovAI/physics-commons-research/blob/bacaf11391230fd2f0630803fa8375d856438906/pc-141-ym-c4-mixed-boundaries/2-limits.md) gives the ratio inequality
$$
 0\le G_b(j+k)\le (24\rho)^{k/s} G_b(j),\qquad j,k\ge1 .
$$
Indeed in each large section the centered plaquette vector is orthogonal to the vacuum. Each excited eigenvalue ratio $r$ satisfies $r^{j+k}\le r^j(24\rho)^{k/s}$. Sum with the same nonnegative weights and pass to the common free limit at fixed $b,j,k$. Two separate absolute upper bounds would not justify division.

If $G_b(j)>0$ and $G_b(j+k)\ge\eta G_b(j)$ for some $0<\eta<1$, every passing size therefore satisfies
$$
 s\ge k\,\frac{\log(1/(24\rho))}{\log(1/\eta)} . \tag{14}
$$
Along a sequence with $k\ge\alpha b$ and fixed $\eta,\alpha>0$, this requires size at least linear in $b$. An arbitrary common positive multiplicative renormalization cancels in this test. Existence of such a nonvanishing neutral ratio is an additional input. The charged bound (12) does not supply it.
