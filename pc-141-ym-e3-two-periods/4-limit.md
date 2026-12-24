# Separately centered measurements at two time periods

This step is independent of the interpolation argument. It can use any source of a lower bound on the transfer gap. It gives a finite comparison and a conditional passage to a jointly taken limit.

## Finite statement

On a single spatial section use $T$ with top eigenvalue one, simple vacuum indexed by 0 and other eigenvalues $0\le v_i\le z<1$. Write $v_0=1$, $Q_P=\operatorname{Tr}T^P=1+R_P$. Take a bounded slab transfer $A$ of width $w$ steps, divided by the original top eigenvalue to power $w$. Its adjoint represents the reflected word. Boundedness is only at each cutoff. Use the **same** insertion for both periods, with the identity represented by $T^w$. For $M>N>2w+l$, $l\ge1$, set

$$
C_P(l)=\min_{c\in\mathbb C}
\operatorname{Tr}\left[T^{P-2w-l}(A-cT^w)^*T^l(A-cT^w)\right],
\qquad B(l)=\sum_{j>0} v_j^l |A_{j0}|^2. \tag{6}
$$

The measured periodic connected pair is $G_P=C_P/Q_P$. The minimizer is $\operatorname{Tr}(T^{P-w}A)/Q_P$, so centering is done separately on each torus. $B$ is the connected vacuum pair, with no excited exterior index. With $\rho=z^{M-N}$ and $\theta=\rho(1+R_N)/(1+\rho R_N)$, we have

$$
0\le C_M-B\le \theta (C_N-B),\qquad
\max\left(0,C_M-\frac{\theta}{1-\theta}(C_N-C_M)\right)
\le B\le C_M . \tag{7}
$$

In particular the error is tested with two connected pairs and trace information. If the vacuum normalization is unavailable one can use $1\le Q_P\le1+r_P$, $R_N\le r_N$. For example a lower bound for $B$ is
$\max(0,(G_M-\bar\theta(1+r_N)G_N)/(1-\bar\theta))$, where $\bar\theta=\rho(1+r_N)/(1+\rho r_N)$. An upper bound is $(1+r_M)G_M$. This follows by monotonicity in the bounds, using $C_N\ge C_M$.

**Proof.** The off-diagonal terms of (6) are independent of the center. Those with exterior index zero give exactly $B$. For each exterior $i>0$ the weight at $M$ is at most $\rho$ times the weight at $N$. For the diagonal terms ignore zero eigenvalues, whose coefficients vanish by the strict clearance. Write $d_i=v_i^{-w}A_{ii}-A_{00}$ for $i>0$, $p_i=v_i^N$, $S=\sum p_i |d_i|^2$, $b=\sum p_i d_i$. At $N$ the diagonal minimum is

$$
V(p)=\min_c\left(|c|^2+\sum p_i|d_i-c|^2\right)
=S-\frac{|b|^2}{1+R_N}.
$$

All sums converge by boundedness and $N>2w+l$. The minimum is monotone in each weight. The diagonal minimum at $M$ is at most $V(\rho p)=\rho S-\rho^2|b|^2/(1+\rho R_N)$. Since $|b|^2\le R_N S$,

$$
\theta V(p)-V(\rho p)=
\frac{\rho(1-\rho)}{1+\rho R_N}\left(R_N S-|b|^2\right)\ge0.
$$

Combine with $\theta\ge\rho$ and rearrange. A two-state transfer with $v_1=z>0$ and a nonconstant diagonal time-zero insertion attains the factor $\theta$. The smaller factor $\rho$ fails in this normalization. This is sharpness for the abstract comparison only.

## Joint Wilson limit and two fixed positive separations

Let $a\downarrow0$ and take periodic spatial squares of side $M$ with $aM\to\infty$. Time period $M$ is the main reading. Use $N=\lfloor68M/125\rfloor$ for the second reading. Either pass the test of [the table](3-certificates.md) at each cutoff with the same row constant $c_*>0$ and $a s\le D<\infty$, or assume directly

$$
v_i\le e^{-\gamma a}\ (i>0),\quad R_P\le e^{-\gamma aP}\ (P=N,M)
$$

with fixed $\gamma>0$. In the first case these follow with $\gamma=c_*/D$ since eventually $M\ge 2s$. One may use a smaller positive $\gamma$ as well. The estimate is uniform over all states of the physical section. For the SU(2) application require the Wilson scaling $ab\to 2/g_{\rm YM}^2>0$ of YM-E3.

Suppose a specified local cyclic OS reconstruction has nonnegative self-adjoint $H$, unit vacuum $\Omega$ with $H\Omega=0$, and the required Wilson matching. The following are the precise pair hypotheses. Use two common physical separations $0<t_1<t_2$ and fitted integers $a l_r\to t_r$. For each element of a **linear** family of words, take its fixed-cutoff transfer, with $a w$ bounded, the same at both separations and periods. Allow padding of words to a common slab for sums. Assume

* The main periodic connected pairs $G_M(l_r)$ tend to $\langle u,e^{-t_r H}u\rangle$, with the centered vectors $u$ dense as a linear subspace of $\Omega^\perp$. This is an identification hypothesis about the specified hierarchy. Centering here subtracts the overlap with $\Omega$, without presupposing uniqueness of the vacuum.
* For these same words and both separations, $e^{-\gamma a(M-N)}G_N(l_r)\to0$. Bounded shorter-period readings suffice. No limit of the shorter-period readings is required.

Then $Q_M,Q_N\to1$ and (7) implies $G_M(l_r)-B(l_r)\to0$. The finite vacuum inequality
$B(l_2)\le e^{-\gamma a(l_2-l_1)} B(l_1)$ passes directly to the limit. Therefore

$$
\langle u,[e^{-t_2 H}-e^{-\gamma(t_2-t_1)}e^{-t_1 H}]u\rangle\le0. \tag{8}
$$

The operator is bounded. Density extends (8) to all of $\Omega^\perp$. Its spectral function is strictly positive on $[0,\gamma)$, excluding this interval on the orthogonal complement, including zero. Thus $\ker H=\mathbb C\Omega$. If some such word has nonzero limiting norm, its two strictly positive readings have ratio $r>0$, giving

$$
\gamma\le\inf\sigma(H|_{\Omega^\perp})\le
-\log(r)/(t_2-t_1)<\infty.
$$

For a single word the same vacuum comparison bounds the **bottom** of its support from above. A two-point inequality for that word alone cannot exclude support below $\gamma$. For a lower spectral bound on its whole cyclic sector require (8) on the linear span of its translates or convergence with the same error control at arbitrarily large fixed separations. Alternatively the subsequential scalar construction of [part 1](1-ratios.md) only uses positivity, normalization and the two readings, with no identification of the entire limiting spectral measure from two values.

## Two useful variants and an obstruction

1. A sufficient growth condition is $e^{-\gamma a(M-N)}\|A\|^2 Q_{N-2w}/Q_N\to0$. Indeed take $c=0$ and apply trace Hölder with conjugate exponents $(N-2w)/(N-2w-l)$ and $(N-2w)/l$ to obtain $G_N(l)\le\|A\|^2 Q_{N-2w}/Q_N$. For $w=0$ the trace ratio is one. For nonzero bounded physical width one can take $N=\lceil3M/4\rceil$ throughout the argument, so $N-2w\ge\lfloor68M/125\rfloor$ eventually and the table implies that the ratio tends to one. On this latter choice, polynomial growth of $\|A\|$ in $1/a$ suffices on an exhaustion with $aM/\log(1/a)\to\infty$. The assumed matching must hold on the exhaustion used.
2. On a single period one may instead use the repeated-word condition of Ursachi, Theorem 2. It is a different measurement. Equation (7) gives a direct alternative when changing the temporal side is feasible and fourth moments are expensive.
3. The exterior condition cannot simply be discarded. As in Ursachi, Section 3.3, use a two-state transfer with $v=e^{-a\gamma}$, width zero, and diagonal insertion $(0,v^{-M/2})$. Then $B=0$, $G_M=1/(1+v^M)^2\to1$, and $G_N=v^{N-M}/(1+v^N)^2$. Thus the shorter-period test fails at exactly its critical rate. This is a finite spectral obstruction, not a gauge-field construction.

No limit with diverging time separation is exchanged with a cutoff limit. The theorem does not supply the seed or the local continuum hierarchy.
