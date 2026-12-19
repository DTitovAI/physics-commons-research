# A finite-width exclusion for old crack paths and a convergent two-corner law

Denis Titov · [PC-90397](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90397) · partial solution

## 1. Comparison with preceding results

Use the [Zhang–Cui reduction](https://github.com/DelicateNorman/crack-history-shielding/blob/21ef5a69a8f0253679fc417ed7301d65658fbce8/proof.md) $B=\pi D/2$. Here $D$ is the difference of the Dirichlet integrals relative to the straight slit after the gap closes. Reflect the path if necessary to have $p(2)\ge0$, and let $P=(1-|x-2|)_+$, $d=1-p(2)$. Then $0\le P-p\le d$ because the difference increases up to 2 and decreases thereafter. The [bound in issue 3573](https://github.com/hmyuuu/OP/blob/51a5ea5ddb5d501e41eb42ec361382cb9f7627fa/problems/PC-090397-crack-history-shielding-bounds/proof.md) excludes $d\ge7/24$. My [earlier result, issue 3654](https://github.com/DTitovAI/physics-commons-research/blob/68fb081d0e2f89c0a8eb2f36fc43165e92ae7d93/pc-90397-local-shielding/proof.md) gives strict local optimality for an unspecified small neighborhood and identifies the unique optimizer at fixed small deficit,
$$ Q_d=P-(d-2|x-2|)_+,$$
with loss comparable to $d^{4/3}$.

**New finite-deficit result.** Throughout $0<d\le7/24$, assume only that
$$ p(x)=P(x)\quad\text{when}\quad |x-2|>\tfrac35 d^{1/3}.$$
Then
$$ D(P)-D(p)>.004\,d^{4/3}. \tag{1}$$
There is no limit on the number of turns in the changed region. In conjunction with issue 3573, this rules out the entire indicated family at every positive deficit, in particular every $Q_d$ for $0<d\le1$. The quantitative bound (1) is asserted only through $7/24$.

[Zhang and Cui, issue 3674](https://github.com/OpenRSI-Foundation/physics-commons/issues/3674) also determine the leading coefficient with a sharper numerical enclosure and an $O(d^{8/3})$ remainder. Their value agrees with the coefficient below. We claim the second coefficient, convergence and the finite-width exclusion as additions.

**Two coefficients and convergence.** For $Q_d$ the loss has a convergent expansion in $d^{4/3}$ at least for $0\le d<2/5$. In particular
$$ D(P)-D(Q_d)=U d^{4/3}+V d^{8/3}+O(d^4),$$
$$ .0398846758<U<.0398846760,\qquad .0076604454<V<.0076604456.$$
The two coefficients for the physical $B$ are in $(.0626507022,.0626507024)$ and $(.0120329995,.0120330000)$. By issue 3654 these are also the first two terms for the minimum loss among all admissible paths of prescribed sufficiently small deficit. The convergence interval for the specified family does not extend the range of the optimizer assertion.

We prove (1) here, the convergent expansion in [scattering.md](scattering.md), and the mode inputs and coefficient formulas in [coefficients.md](coefficients.md). The unresolved comparison concerns paths that can change farther away even when $d<7/24$.

## 2. Paying for the two lips separately

The cut domain is $0<x<3$, $p(x)<y<2\pi+p(x)$. Let $u$ be the reference harmonic function for $P$, one on the left, zero elsewhere. We use Dirichlet competitors agreeing with $u$ near the left end. The difference of their energies relative to $u$ bounds $D(p)-D(P)$ from above. This follows directly by the fixed-strip formula (4) of issue 3654, since the shear is unchanged on $x<1$. Equivalently one may subtract the common left-corner divergence. All the changes below have finite energy and agree with the reference for $x<1$.

There is an exact sector of radius one at each apex $(2,1)$ and $(2,1+2\pi)$, of angle $3\pi/2$ on the lower lip and $\pi/2$ on the upper lip. Use angles $\theta$ measured counterclockwise inside each sector from its initial side. Write the regular expansions
$$u_L=\sum_{j\ge1} a_j r^{j\kappa}\sin(j\kappa\theta),\qquad
 u_U=\sum_{j\ge1} b_j r^{2j}\sin(2j\theta),\qquad \kappa=2/3.$$
In each expansion $|a_j|\le j a_1$, $|b_j|\le j b_1$ by positivity on every arc of radius less than one, $|\sin(jt)|\le j\sin t$ on $[0,\pi]$, and passing the radius to one. We use the enclosures
$$a_1>.2699,\quad a_3>0,\quad 0<b_1<.0631,\quad |b_2|<.22b_1.$$

### The gain is compulsory

Extend $u$ by zero through the lower lip into the enlarged region. In coordinates about the lower apex the disk of radius $R=d/\sqrt2$ is available, by $p(2+t)\le1-d+|t|$. In this disk add a multiple of $\phi=(1-(r/R)^\kappa)_+$, whose energy on the whole disk is $\pi\kappa$. The negative gradient pairing with the extended solution is
$$L=-\int\nabla u\cdot\nabla\phi=\sum_{j\ {\rm odd}}\frac{2a_j R^{j\kappa}}{j+1}.$$
Indeed the two ray fluxes cancel for even $j$, and the radial integral on one ray is $j\kappa\int_0^R r^{j\kappa-1}\phi(r)dr=R^{j\kappa}/(j+1)$. There is no vertex term. Taking the multiple $L/(\pi\kappa)$ saves $L^2/(\pi\kappa)$. With $q=R^{2\kappa}$ the first mode, sign of the third and absolute bound starting at five give
$$ L\ge a_1 R^\kappa(1-2q^2/(1-q)).$$

### An upper bound for the cost

Let $w=\tfrac35 d^{1/3}$ and $t=|x-2|$. Where $t\le w$ the vertical displacement $h=P-p$ is at most $\min(d,2(w-t))$. The entire removed upper region lies inside the sector of radius
$$r_0=\sqrt{2w^2+d^2/2},$$
since $t^2+(t+h)^2$ is maximized under this bound at $t=w-d/2$ (use the two intervals on either side). Here $w\ge d/2$ and $r_0<1$.

Pay for deleting this whole sector. Make the competitor zero up to $r_0$ and interpolate harmonically in the annular sector from $r_0$ to radius $\rho$ with the original data on $\rho$, $r_0<\rho<1$. Restricting the resulting competitor to the new domain costs no additional energy. For mode $j$ the radial profile is proportional to $r^{2j}-r_0^{4j}r^{-2j}$. Its energy is the outer boundary pairing, thus the regular disk energy $\pi j b_j^2 \rho^{4j}/2$ times $(1+(r_0/\rho)^{4j})/(1-(r_0/\rho)^{4j})$. Subtract the regular energy and take $\rho\uparrow1$, justified by geometric domination. The total increase is
$$\pi\sum_{j\ge1}\frac{j b_j^2 X^j}{1-X^j},\quad X=r_0^4.$$
The two changes have disjoint supports. All trace conditions hold also for Lipschitz graphs, by the zero extensions through Dirichlet arcs.

Put $T=d^{4/3}$, $Y=(2(3/5)^2+T/2)^2$, so $X=TY$. Divide by $T$. The gain is bounded below and the cost above, respectively, by
$$
 \frac{.2699^2(1-2q^2/(1-q))^2}{2^{2/3}\pi\kappa},
\qquad
 \frac{\pi(.0631)^2Y}{1-X}
 \left(\frac{1+4X+X^2}{(1-X)^4}-(8-2(.22)^2)X\right).
$$
For the latter use $\sum j^3X^{j-1}$ with the second coefficient replaced. All its series coefficients are positive. The worst case for both bounds is $d=7/24$, where the first exceeds $.02045$ and the second is below $.01575$. This proves (1) without using the asymptotic expansion.
