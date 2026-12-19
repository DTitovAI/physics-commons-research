# Full-slope stability of the old crack, including the exact near-top optimizer at fixed midpoint

This is a partial solution of [PC-90397](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90397). The [problem and reduction of Zhang and Cui](https://github.com/DelicateNorman/crack-history-shielding/blob/21ef5a69a8f0253679fc417ed7301d65658fbce8/proof.md) give $B=\pi D/2$ and quadratic-order optimality. The [full-slope comparison in issue 3573](https://github.com/hmyuuu/OP/blob/51a5ea5ddb5d501e41eb42ec361382cb9f7627fa/problems/PC-090397-crack-history-shielding-bounds/proof.md) excludes $|p(2)|\le17/24$ and gives $0.09073869<D(P)<0.09088308$. Here I exclude a neighborhood of the opposite end of that search, with a sharp power law.

## 1. Results

Write $P=(1-|x-2|)_+$ on $[0,3]$. All paths vanish on $[0,1]$ and at 3 and have Lipschitz constant at most one. By reflection we can take $p(2)\ge0$. Put $d=1-p(2)$. There exists $d_0>0$ such that for $0\le d<d_0$,

$$
 D(P)-D(p)\asymp\int_1^3 (P-p)(x)|x-2|^{-2/3}\,dx.                 \tag{1}
$$

At each fixed $0<d<d_0$ the unique maximizer with this midpoint is

$$
 Q_d(x)=P(x)-(d-2|x-2|)_+ .
$$

In fact, writing $J_-=[1,2], J_+=[2,3]$ and $c_\pm=2\pm d/2$, we have

$$
 D(Q_d)-D(p)\asymp
 \sum_{\pm}\int_{J_\pm}(Q_d-p)(x)|x-c_\pm|^{-2/3}\,dx.          \tag{2}
$$

Here and below comparison constants are positive, independent of $d$ and of all slope changes. In particular the smallest loss at prescribed small uniform distance $d$ from $P$ is of order $d^{4/3}$, attained by $Q_d$. Indeed $P-p$ rises weakly to $d$ and then falls weakly to zero, and scaling the integral in (1) for $Q_d$ gives that order. This includes the case of two full slope reversals collapsing into the original turn. A separate numerical enclosure is

$$
                 0.0908092928<D(P)<0.0908092930.                \tag{3}
$$

The neighborhood size in (1)–(2) is existential. These statements do not join up with the exclusion in issue 3573 to prove global optimality.

## 2. Shape derivative and stress measures

For a polygonal history $q$ cut the cylinder open to
$\Omega_q=\{0<x<3,\ q(x)<y<2\pi+q(x)\}$.
Let $u_q$ be the bounded harmonic function with value one at the left end and zero on the other sides. It lies in $[0,1]$. Denote by $\mu_q^L,\mu_q^U$ the measures $|\partial_n u_q|^2\,dx$ on the lower and upper graphs, projected to $x$. Set $\sigma_q=\mu_q^L-\mu_q^U$.

Here are the variational details used from [the proposal, Sections 4–7](https://github.com/OpenRSI-Foundation/physics-commons/issues/3419) and [issue 3573, Section 1](https://github.com/OpenRSI-Foundation/physics-commons/issues/3573). We use their tip reduction $B=\pi D/2$. On $S=(0,3)\times(0,2\pi)$ the shear has energy matrix
$A_v=\left(\begin{smallmatrix}1&-v\\-v&1+v^2\end{smallmatrix}\right)$ with $v=q'$. With $U=u_0$ the finite difference is the minimum over $w\in H^1_0(S)$ of

$$
 \int_S|\nabla w|^2+
 \int_{x>1}\nabla(U+w)^T(A_v-I)\nabla(U+w).                    \tag{4}
$$

Indeed one can first subtract the stationary straight solution at positive gap. On the right of 1 its gradients converge uniformly by harmonic compactness and boundary reflection. The zero-trace variation spaces (matching across the uncut gap) decrease to $H^1_0(S)$, so coercivity, weak lower semicontinuity and fixed limiting tests give (4). The pulled-back solution is $U+w$. Boundedness and the side values also follow by taking the positive-gap limit. With a.e. convergence of uniformly bounded slopes, (4) is continuous. Subtract its Euler equations and use the uniform coercivity and dominated convergence applied to the coefficient difference times the limiting gradient on the right of 1.

For two polygonal histories $T,p$ let $k=T-p$ and $q_t=T-tk$. Then

$$
 D(T)-D(p)=\int_0^1\int k\,d\sigma_{q_t}\,dt.                    \tag{5}
$$

To verify the sign, the velocity in physical coordinates is $V=(0,-k(x))$. Differentiation of (4) at the minimizer gives the integral of
$\operatorname{div}V|\nabla u|^2-2\nabla u^T DV\nabla u$. The change of minimizer costs second order by subtraction of the Euler equations. This integrand is the divergence of $V|\nabla u|^2-2(V\cdot\nabla u)\nabla u$. Boundary traction on a zero side is $-V\cdot n\,|\partial_nu|^2$. Thus the derivative is $-\int k\,d\sigma_{q_t}$. No vertex terms survive. Wedge separation gives $|\nabla u|=O(r^{\pi/\theta-1})$ at zero-boundary corners of interior angle $\theta<2\pi$, and the left end is untouched. One can partition at the breakpoints of the velocity as the internal fluxes cancel.

We give uniform estimates without a uniform bound on the number of vertices. Only $x\ge1$ and a small neighborhood thereof will matter.

* At any point of either lip the graph bound gives a containing sector of angle $3\pi/2$ for the adjacent domain. In a fixed small disk the opposite lip is absent and the left end is absent. Comparison with zero side data and one on the circular arc gives $u_q\le C r^{2/3}$ within radius $r$ of that point. The estimate follows by the sine expansion in the sector at half radius or less, with the remaining radii covered by boundedness. A zero end wall only improves the comparison.
* In a disk of radius $4r$ about a lip point suppose $u_q\le M$. The flux mass on that lip inside radius $r$ is at most $C M^2/r$. Use the divergence identity above with a vertical constant vector times a smooth cutoff supported in radius $2r$ equal to one inside $r$. The end wall gives zero, and only one lip is present for small radii. Bound the bulk integral by $C/r$ times the local Dirichlet integral, bounded by $C M^2$ by testing harmonicity with $u_q$ times a squared cutoff. In particular either mass above any length-$r$ interval is at most $C r^{1/3}$, by increasing the radii by a fixed factor. Larger intervals follow by finite covering.
* As $q\to P$ uniformly the lip masses converge weakly on $[1,3]$, even for oscillating slopes. On common interior compact sets the solutions converge by harmonic compactness, the cone bound and uniqueness (use logarithmic barriers at the two left corners). For convergence of the bulk stress against fixed smooth cutoffs away from the left end, extend each solution by zero through the zero sides. Local weak $H^1$ convergence follows by the same energy bound. For every smooth compact cutoff $\chi$ there, $\int\chi|\nabla u|^2=\frac12\int\Delta\chi\,u^2$ by testing with $\chi u$. This proves local strong gradient convergence using nonnegative cutoffs. Apply the vertical divergence identity separately near the two limiting lips with cutoffs equal to the desired test function of $x$ there. Endpoints do not carry atoms, uniformly by the preceding estimate. In particular the integrals over intervals converge even for converging endpoints.

## 3. The signed primitive and the two peak geometries

The only numerically assisted sign input is proved in [certificate.md](certificate.md) by a conformal polygon calculation. For every nondegenerate interval $I\subset[1,3]$ containing 2, even as endpoint,

$$
                         \sigma_P(I)>0.                       \tag{6}
$$

We treat two choices of $T$ at once. For (1) take $T=P$, one interval $J=[1,3]$, peak $c=2$. For (2) take $T=Q_d$, working separately on each $J=J_\pm$, $c=c_\pm$. In either case $k\ge0$ rises weakly from zero to $e=k(c)$ then falls weakly to zero on $J$, with $e\le d$ and Lipschitz constant at most 2. This follows from the unit slopes of $T$ on each piece and matching endpoint values. On the chosen interval the displacement of $q_t$ from $T$ is at most $te$, even if the displacement in the other half is much larger.

We prove that for sufficiently small $d$, simultaneously for all intervals $I\subset J$ of length $r>0$ containing $c$,

$$
 |\sigma_{q_t}(I)|\le C r^{1/3},\qquad
 \begin{cases}
 \sigma_{q_t}(I)\ge a r^{1/3} & r\ge te,\\
 \sigma_{q_t}(I)\ge-C(te)^3 & r<te ,
 \end{cases}                                                   \tag{7}
$$

with $a>0$. The absolute bound was proved in Section 2. For lengths bounded below the positive assertion follows by compactness from (6), since $c\to2$ and $\|q_t-P\|_\infty\le d$. It remains to prove the small-scale bounds.

### Upper lip

About $(2,2\pi+1)$ the domain is below the downward right-angle wedge boundary since $q_t\le P$. Thus $u_{q_t}\le C R^2$ within small radius $R$ of that point by the same sector comparison. The same estimate holds uniformly around $(c,2\pi+T(c))$. Indeed for a displaced peak it holds at radii $R\ge d/8$ by inclusion in a disk about the original peak of radius $R+d$. At smaller radii use the downward right-angle wedge at the displaced peak, valid inside radius $d/4$ since $q_t\le Q_d$ and the other half is absent. Its arc data are at most $C d^2$, giving the claimed bound. The projected lip over $I$ is within $C(r+te)$ of that peak. Applying the cutoff estimate at scale $r+te$ gives

$$
                        \mu^U_{q_t}(I)\le C(r+te)^3.             \tag{8}
$$

### Lower lip

For $r\ge te$ we claim $\mu^L_{q_t}(I)\ge b r^{1/3}$ for all sufficiently small $r,d$, with $b>0$. We supply the nondegeneracy and compactness arguments.

The fixed domain $P(x)<y<\pi$ is contained in every $\Omega_{q_t}$. Its bounded harmonic solution $v$ with left data one and other data zero minorizes $u_{q_t}$. In a central angular subsector about the upward ray at $(2,1)$ it satisfies $v\ge b_1 R^{2/3}$ at small distance $R$. Indeed its positive arc data on a smaller subarc give this by comparison with the first-term asymptotics in the $3\pi/2$ sector. The subsector may be any compact angular subinterval of that sector.

There is a uniform positive lower bound $u_{q_t}(c,T(c)+12r)\ge b_2 r^{2/3}$ for small $r,d$. For $T=P$ or $r\ge d/8$ use $v$ directly, since the height above 1 is at least $8r$ for a displaced peak and the horizontal offset is at most $4r$. If $r<d/8$, the sector of radius $d/4$ above the displaced tent is contained in the domain. A central subarc has $v\ge b_3 d^{2/3}$, as its points lie strictly above the original sloped segment by a fixed fraction of $d$. Sector comparison gives the lower bound on its central ray for $12r\le d/8$. For $d/8\le12r<12d/8$ use $v$ again. In units of $d$ the ray here stays in a compact subset of the original open sector separated from the vertex. All comparisons are uniform under left-right reflection.

If the flux claim failed along $r,d\to0$, translate $(c,T(c))$ to zero, divide coordinates by $r$ and values by $r^{2/3}$. The rescaled graphs have slope bound one and ordinate in $[-1,0]$ at zero. Pass to a locally uniform limit graph. The rescaled solutions extended by zero below are locally bounded by the cone estimate and have an interior harmonic limit above that graph, nonzero at $(0,12)$ by the last paragraph. The cone estimate at all graph points makes the limit continuous and zero there. The rescaled interval has length one and after passage to a subsequence contains a fixed subinterval of positive length in its interior. On the vertical strip over this subinterval, the distributional Laplacian of the zero extension tends to zero. In fact it is carried by the graph with density given up to sign by the normal derivative against arclength, by integration by parts. Its total variation on that strip is at most $\sqrt{2}$ times the square root of the rescaled projected flux mass, which is $r^{-1/3}\mu^L_{q_t}(I)$ and tends to zero under the assumed failure. Local boundedness and a.e. convergence pass the distributional identity to the limit. The limit is then harmonic across this open piece and vanishes below it. This contradicts positivity above it by uniqueness of harmonic continuation and the strong maximum principle. This proves the claim, and (8) now gives (7).

## 4. Integration without any restriction on the number of turns

Write $r(s)$ for the length of the interval where $k>s$ inside $J$, $0<s<e$. Endpoint conventions are harmless. With $H=\int_0^e r(s)^{1/3}\,ds$,

$$
 H\asymp\int_J k(x)|x-c|^{-2/3}\,dx,\qquad H\ge(3/4)e^{4/3}.
$$

Indeed each interval contains $c$, and its two half lengths have cube roots summing to between $r^{1/3}$ and $2^{2/3}r^{1/3}$. Also $r(s)\ge e-s$ by the slope bound and the zero endpoint values. The case $e=0$ is immediate.

Layer integration of (7) bounds the contribution in (5) by $C H$ in absolute value. For $0\le t\le1/8$ the layers with $r(s)<te$ account for at most $e(e/8)^{1/3}\le2H/3$ in $H$. Thus the remaining layers in this time window contribute at least $aH/24$. At any time all layers of length at least $te$ contribute nonnegatively and the total possible negative charge from shorter layers is at most $C e^4$. Decrease $d_0$ to absorb this in half the lower bound. This proves both comparisons for polygons. Interpolate arbitrary histories on refining grids containing the midpoint, endpoints, 1 and the relevant peaks. The slopes converge a.e. by differentiation, so (4) and dominated convergence on the right sides give the full Lipschitz assertions.

The proof uses a local scale separation at the peak and a strict signed integral on the unperturbed polygon. Neither asserts the same sign for every intermediate polygon at a fixed, macroscopically large deficit.
