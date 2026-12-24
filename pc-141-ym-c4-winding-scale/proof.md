# YM-C4. A winding obstruction through order $b/\log(2+b)$

**Partial result.** Isotropic three-dimensional Wilson theory with $SU(N)$, $N=2$ or $3$, at unit spacing. Use coefficient $b$ on the real unnormalized defining trace, once per elementary square, and product probability Haar measure. All constants below depend only on $N$. The results concern a specific finite criterion, charged observables and rectangular loops. The free-limit neutral plaquette decay problem remains open.

## Main theorem

Let $s\ge3$ be an integer and use a spatial cylinder with one circle of $L=2s$ edges and a free interval of $L$ edges. Use the full boundary plaquette weights. Write $Z_P(t)$ and $Z_F(t)$ for Wilson integrals on this section with periodic and free time of length $t$. For all sufficiently large $b$,
$$
 \frac{Z_F(s)Z_P(s)}{Z_F(2s)}-1\le 1/25
 \quad\Longrightarrow\quad
 s>c\,b/\log(2+b).
$$
In particular the three-ratio test of [6601](https://github.com/OpenRSI-Foundation/physics-commons/issues/6601) requires at least this scale. We give no sufficient size as a function of $b$.

More precisely, in the time-$s$ physical trace and for $L\le b$, the fraction in all nontrivial spatial center-charge sectors is at least
$$
 \frac{N-1}{N^3}-C\left(L\log(2+L)/b+\sqrt{L/b}\right).
$$
This is also a lower bound on the contribution of a reserved cut to the normalized variance in [part 1](1-seam.md). At infinite time with fixed spatial section, for even $6\le L\le c'b/\log(2+b)$ the largest winding-sector eigenvalue divided by the vacuum eigenvalue is at least $1-C/b$.

## Proof structure

1. [The last cut](1-seam.md). The ratio converted to $p/(1+p)$ is a normalized squared projection error. The nontrivial center sectors contribute only after a full cut starts to be revealed.
2. [Two periodic axes](2-rectangles.md). A rectangle with side $m$ in the remaining direction and lag $n$ shorter than the first period has expected squared Frobenius defect at most $C\max(m,n)\log(2+\min(m,n))/b$, provided both periods are at least $m/2$. Average over lags, choose a random anchor, and spread the endpoint legs on dyadic scales. This is the main estimate.
3. [Winding correlations](3-winding.md). Apply the rectangle bound to two half arcs. A seam character identity bounds the row norm below. A weighted trace comparison gives the charged fraction, proving the theorem with part 1. A separate fixed-section limit proves the eigenvalue bound.
4. [Periodic limits](4-periodic.md). Log convexity extends the small-defect range to arbitrarily long loops. This gives an upper bound on the logarithmic cost per unit area at large sides of order $\log^2(2+b)/b^2$. For SU(2) we also give a two-sided consequence using [6645](https://github.com/OpenRSI-Foundation/physics-commons/issues/6645).
   Under the separate additional hypothesis of a nonvanishing ratio of two neutral plaquette correlations a distance of order $b$ apart, (14) gives a linear necessary scale. This last implication uses the spectral and free-limit results of 6601.

5. [Prior work](5-comparison.md) and [internal checks](audit.md) describe the increment over the earlier estimate and its limitations.

There is no assumption of a mass gap, a continuum limit, exponential clustering or equivalence of boundary conditions. None is concluded.
