# A perimeter scaling limit, a zero Creutz force, and a sharp test for extracting the static force

**Partial result for [YM-E4](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E4/), PC-141.** Parts I–IV concern the Wilson measure itself. Part V and the examples address which extra information on limiting rectangles suffices to recover the large-time derivative. The two questions have different hypotheses.

## The lattice result

On the periodic hypercube of side $N$ use probability Haar links, group $SU(3)$ and density proportional to

$$
 \exp\left(b\sum_p\operatorname{Re}\operatorname{Tr}U_p\right),\qquad b=\beta_W/3,
$$

with each unoriented square counted once. Write $W(m,n)$ for the expected trace divided by three of the defining rectangle of integer sides $m,n$. It is real. All statements include odd and even $N$. Let

$$
 c_F=8/3,\qquad \kappa=c_F G(0),\qquad
 G(0)=\int_{[-\pi,\pi]^3}\frac{d^3u}{(2\pi)^3\,2\sum_{j=1}^3(1-\cos u_j)} .
$$

**Theorem 1.** Suppose $b\to\infty$, $N/b\to D\in(0,\infty]$, $m/b\to x>0$, $n/b\to y>0$ and $\max(x,y)<D/2$. Then

$$
 W(m,n)\longrightarrow e^{-\kappa(x+y)} .
$$

The expression is a perimeter exponential with coefficient $\kappa/2$ per unit of the rescaled perimeter. There is no assumed thermodynamic limit, factorization, mass gap or continuum convergence. The proof fixes a transverse network before taking its size to infinity.

**Corollary 2.** Take the E4 physical side $L$, $a=L/N$, $ma\to R$, $na\to T$ with $0<R,T<L/2$. Along any sequence with $\liminf ab>0$ the one-cell force

$$
 C_{a,L}(m,n)=-a^{-2}\log\frac{W(m+1,n+1)W(m,n)}{W(m+1,n)W(m,n+1)}
$$

tends to **zero**. Consequently if the prescribed iterated limit exists and is nonzero at even one fixed physical rectangle, one must have $a b(a)\to0$ in the cutoff limit at each sufficiently large allowed physical side. The same necessity holds for the positive large-distance static limit in E4. No sufficiency is asserted.

**Proof of the corollary.** From any subsequence take a further one with $ab\to\lambda\in(0,\infty]$. If finite, Theorem 1 gives the positive limit $\exp[-\kappa(R+T)/\lambda]$ for every moving rectangle in the indicated open square. For $\lambda=\infty$ the small-side bound in [I](1-transfer.md) gives 1, since $m+n=o(b)$ and both sides stay below $N/2$. On each such subsequence the limit logarithm is affine. To pass the mixed difference through the cutoff use [Huai-Ming Yu #4733, §§2–4](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-E4/proof.md). In detail, the separate positive exponential representations in [I](1-transfer.md) give bounded pure fourth log derivatives on compact interior line segments from bounded log values on slightly enlarged rectangles. The latter follow by subsequential compactness from convergence along every moving rectangle. The sixteen-point comparison of that work has error at most $300 M h^2$ with $M$ the fourth derivative bound and $h$ a coarser mesh multiple. For fixed positive physical comparison step rounded to the grid, the coarse tensor interpolant has mixed derivative tending to zero. Send the physical step to zero. Every subsequence gives the same zero force, even when the unnormalized loops themselves have different subsequential limits.

If the large-volume answer at one rectangle is nonzero, the fixed-volume cutoff answers there must be nonzero for all sufficiently large allowed $L$. Any subsequence at such a side bounded away from zero in $ab$ contradicts this. A strictly positive static limit at some distance requires a nonzero answer at some finite time. This argument preserves the order of limits.

## How the bounds match

1. [Finite periodic transfer and paths](1-transfer.md) gives a uniform lower bound $\exp[-C((m+n)/b+mn/b^2)]$ and controls errors in changing paths.
2. [Averaging in two transverse directions](2-lanes.md) finds a mesoscopic average that retains exactly its squared norm as overlap with the original line. The two transverse widths grow at different rates.
3. [Endpoint variations](3-endpoints.md) optimizes the energy of that average with finite circulation corrections. The per-endpoint energy is proportional to the surviving squared norm. A bare absolute energy bound would lose the sharp coefficient.
4. [Return to the straight line and upper bound](4-match.md) uses positivity at positive time, interchanges the two sides and matches the coefficient by a local score bound.

## A separate result on the long-time step

For other trajectories suppose a normalized limiting rectangle $Z(r,t)$ with separate positive exponential spectra is available, for example under hypothesis A of [Yu #4733](https://github.com/OpenRSI-Foundation/physics-commons/issues/4733). Put $g=\log Z$ and $V(r)=-\lim_{t\to\infty}g(r,t)/t$. The estimates in [V](5-static.md) give the following local statement under the finiteness and tangent conditions there.

**Theorem 3.** At a point of contact of order $1+\alpha$ with the tangent of $V$, $0<\alpha\le1$, an error $g(r,t)+tV(r)=o(t^p)$ at that point, with $p=\alpha/(1+2\alpha)$, suffices for $-g_{rt}(r,t)\to V'(r)$. A three-time test is given at the borderline $O(t^p)$. For $O(t^q)$, $0<q<p$, the force error is $O(t^{-[\alpha-(1+2\alpha)q]/(1+\alpha)})$. Both the critical exponent and the power rate below it are sharp for separate spectra, by [symmetric examples](6-sharpness.md) with positive force. At $\alpha=1$ the potential in the example is analytic and the borderline error is of order $t^{1/3}$.

These examples are abstract rectangle laws. A positive string tension in the remaining physical regime, or verification of the extra conditions there, is open here. See [audit](audit.md) for sources and checks.
