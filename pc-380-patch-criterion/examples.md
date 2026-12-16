# Separating the roles of large scales and topology

## 1. A connected hyperuniform example with every positive frequency in the spectrum

For any prescribed binary contrast $0<e_-<e_+<\infty$ and fraction $0<f<1$, there is a stationary isotropic translation-mixing high-phase network with bounded pores, volume-fraction hyperuniformity and **no Maxwell gap at all**. This example allows thin sheets and small features. It makes no claim of uniform tetrahedral coordination.

Take saturated Poisson parking in three dimensions with exclusion distance one. Voronoi cells $C_p$ contain $B_{1/2}(p)$ and lie in $\overline B_2(p)$. The law and exponential stabilization used below follow from [Gloria and Penrose, Proposition 2.1 and Lemma 2.4](https://arxiv.org/abs/1203.1140). Marks are independent at accepted sites. In each cell take

* a random pitch $d_p$ uniform on $(0,d_*)$, for a sufficiently small constant $d_*$,
* an independent uniform direction $n_p$ and phase $\alpha_p$ uniform modulo one.

Put the entire outer shell of $C_p$ around the core $C'_p=p+(1-d_p)(C_p-p)$ in the high phase. Use $1-(1-d_*)^3<f$. Fill the core with high layers where

$$
 \left\{\frac{n_p\cdot(x-p)}{d_p}+\alpha_p\right\}<\tau_p.
$$

Here braces mean fractional part. Choose the threshold so the total high volume in $C_p$ is exactly $f|C_p|$. This is possible by continuity of the filled volume in the threshold. For $d_*$ small the projection of the inner ball covers a whole pitch in every direction, so the threshold is unique. It varies measurably (indeed continuously for a fixed cell at positive pitch) by dominated convergence, since the jump planes are null sets. All shells connect through shared faces, and every positive-volume slab in the core touches its shell through a relatively open patch by taking a line in a layer plane to the core boundary. Use the high representative including joining interfaces. Low components have diameter at most 4. Bounded cell size also bounds distance to each phase.

The law is an equivariant local decoration of marked parking. A fixed bounded box only needs the accepted process in a fixed enlargement to determine its cells. By exponential stabilization, truncation of the underlying Poisson rain at distance $r$ changes it with probability at most $C e^{-cr}$ for constants depending on box size. Two widely separated boxes are therefore exponentially decorrelated by comparing to independent truncations. This gives mixing by approximation. Isotropy comes from the independent local directions without a global orientation.

For a ball $B_T$, write the integral of $\mathbf1_{\rm high}-f$ as a sum of contributions from cells grouped by the unit cubes containing their sites. Only cubes within bounded distance of the boundary can contribute, by exact cell balance. There are $O(1+T^2)$ such cubes. Each contribution is uniformly bounded by packing, and the covariance between two is bounded by a uniform constant times an exponential in minus their distance by the same truncation argument. Thus the variance is $O(1+T^2)$, proving volume-fraction hyperuniformity. The indicator covariance itself decays exponentially, so its Fourier density is real analytic in real wave numbers and continuous, with value zero at the origin. It cannot vanish on an open ball since its total spectral mass is $f(1-f)>0$. The example is not stealthy.

**Rare aligned patches.** On any fixed ball the coefficient can, with positive probability, be made arbitrarily close in $L^1$ to a stack of planar layers of common small pitch $d$ and fraction $f$, with high region $\{x_3/d\}<f$ in fractional-part notation. More precisely for any fixed ball the error can be made $O_{\rm ball}(d)$ for every sufficiently small $d$. Conditional on the parking cells there are only boundedly many relevant sites. Set their ideal pitches to $d$, normals to the third coordinate and phases to $p_3/d$ modulo one. Relative to the desired stack, inserting the shell costs $O(d)$ in volume per cell. The desired stack fills any such convex core with error at most $O(d)$ from fraction $f$, by integrating along lines parallel to the third axis (at most two end periods per fiber and uniformly bounded projection area). Adjusting the threshold costs only the absolute volume correction because the layer sets are nested. The estimate is uniform over cells. Small neighborhoods of the ideal marks have positive conditional probability and retain the estimate with slack by continuity. Averaging gives positive probability. In particular it is unnecessary for an exact infinite aligned stack to occur.

**Waves with controlled residual.** For an ideal stack write $e_d(z)$ for its permittivity, $e_0=f e_++(1-f)e_-$, $z=x_3$, and choose
$E=(u(z),0,0)$, $H=(0,v(z),0)$. At any fixed $w>0$ the Maxwell equations reduce to

$$
 u'=iwv,\qquad v'=iw e_d u,\qquad (u(0),v(0))=(1,\sqrt{e_0}).
$$

These continuous, piecewise smooth fields converge uniformly on every fixed finite $z$ interval as $d\downarrow0$ to $(1,\sqrt{e_0})\exp(iw\sqrt{e_0}z)$. Indeed in the integral equation subtract the averaged solution, integrate the oscillatory error against the smooth averaged solution using a bounded $O(d)$ primitive of $e_d-e_0$, and use Gronwall on both sides of zero. No uniform-in-length homogenization is needed.

Take a fixed nonzero smooth compact cutoff dilated to $B_R$. First choose $R$ large, then $d$ sufficiently small depending on $R$. On this ball the ideal fields are bounded above and bounded away from zero in combined norm by constants independent of $R$. For a patch from the positive-probability event just described, substitution of these fields times the cutoff in $LU-wWU$ costs a normalized $O(1/R)$ for the cutoff and at most
$C_w \|\varepsilon-e_d\|_{L^1(B_R)}^{1/2}/R^{3/2}$
for replacement of the bounded coefficient. No derivative falls on that replacement. Take $d$ still smaller if necessary. By [the patch criterion](criterion.md), $d(w,\sigma(M))=0$ almost surely. Countably many rational $w$ and spectral closedness suffice for the full positive half-line. This argument uses rare structure at fixed positive filling in **every** cell, in contrast with using near-empty balls.

## 2. Uniform stability under small local volume changes

Here is a converse tool for assessing necessity. For scalar elliptic coefficients write $\alpha=1/\varepsilon$, with common bounds $0<l\le\alpha\le h$. Denote the divergence-free magnetic operator by $B_\alpha$ as in [the width proof](width.md). There exist $C<\infty$, $\gamma>0$ depending only on $l,h$ such that

$$
 \|(1+B_\alpha)^{-1}-(1+B_\beta)^{-1}\|_{2\to2}
 \le C\left(\sup_{j\in\mathbb Z^3}\int_{j+[0,1]^3}|\alpha-\beta|\right)^\gamma .
 \tag{6}
$$

No small contrast or interface regularity assumption enters.

Here are details of the higher-integrability step. Put $a_0=(l+h)/2$ and extend the magnetic form to the entire vector $H^1$ space by adding $a_0\|\mathrm{div}\,u\|_2^2$. The identity for curl and divergence norms gives coercivity after addition of the mass. The divergence-free and gradient subspaces reduce this extension by Fourier decomposition. Write $T=1+\mathrm{curl}\,\alpha\,\mathrm{curl}-a_0\nabla\mathrm{div}$ in weak form. For $u=T^{-1}g$ the energy bound gives $\|u\|_{H^1}\le C\|g\|_2$. For a smooth cutoff $\chi$ supported in a fixed enlargement of a unit cube $Q$, equal to one on $Q$, $v=\chi u$ satisfies

$$
 Tv=F+\mathrm{curl}\,P+\nabla D,\quad
 F=\chi g+\nabla\chi\times\alpha\,\mathrm{curl}\,u-a_0(\nabla\chi)\mathrm{div}\,u,
 \quad P=\alpha(\nabla\chi\times u),\quad D=-a_0\nabla\chi\cdot u.
$$

With $G=(1-a_0\Delta)^{-1}$ and $Y=\mathrm{curl}\,v$ this gives

$$
 Y=\mathrm{curl}\,G F+\mathrm{curl}\,G\,\mathrm{curl}\,P
  +\mathrm{curl}\,G\,\mathrm{curl}\,[(a_0-\alpha)Y].
$$

The multiplier $\mathrm{curl}\,G\,\mathrm{curl}$ has $L^2$ norm at most $1/a_0$ by its symbol $(|\xi|^2 I-\xi\xi^*)/(1+a_0|\xi|^2)$. It is bounded on $L^4$ by the standard Mihlin multiplier theorem (derivatives through order two have the required rescaled bounds). By interpolation there is $2<p<4$ such that the last operator including multiplication has norm strictly below one on $L^p$, since $(h-l)/(2a_0)<1$ on $L^2$. The first term is controlled in $L^p$ by $\|F\|_2$ through $H^1$ embedding, the second by $\|P\|_p$. Both terms also belong to $L^2$, so the two Neumann series give the same distribution. Applying local Sobolev embedding on the enlarged cube $Q^*$ gives

$$
 \|\mathrm{curl}\,u\|_{L^p(Q)}
 \le C(\|g\|_{L^2(Q^*)}+\|u\|_{H^1(Q^*)}).
$$

The squares sum to at most $C\|g\|_2^2$ by bounded overlap. Pair the weak resolvent identity with two unit data. On each cube the form difference is bounded by $\|\alpha-\beta\|_{p/(p-2)}$ times the two local curl $L^p$ norms. Use the common coefficient bound and sum by Cauchy–Schwarz. This proves (6) with $\gamma=1-2/p$.

In particular every compact frequency subinterval of a positive open gap persists after a sufficiently small such change. Map $\omega$ to $(1+\omega^2)^{-1}$ and use the norm bound for bounded self-adjoint resolvents. The transformed compact set has positive distance to the old spectrum, including any limit at zero. The same reasoning compares spectra on fixed bounded positive ranges, also for small contrast adjustments.

## 3. Conditional destruction of hyperuniformity without closing an interior interval

Suppose a stationary ergodic isotropic binary seed at positive fractions has a complete gap. The following constructions retain any prescribed compact subinterval in it for small enough modification. They concern volume statistics of the material itself.

1. **Fixed mean filling.** Independently overlay a new saturated marked parking process. In disjoint radius-$r$ balls about its sites independently reset the entire ball to high with probability $f$ (the original high fraction) and low otherwise. The new expected fraction remains exactly $f$, hence so does the spatial fraction by ergodicity. The changed volume per unit cube is uniformly $O(r^3)$ by packing. Conditional on the seed and sites, each fully contained ball contributes independent variance $f(1-f)|B_r|^2$ to the high volume. Their number in a large observation ball is at least a constant times its volume. Thus the material fails hyperuniformity and cannot have a stealthy interval at the origin. Indeed a spectral hole there would give subvolume variance by the ball Fourier decay, $|\widehat{\mathbf1}_{B_T}(q)|\le C T/|q|^2$ away from zero for $T\ge1$. This surgery does not guarantee connectivity.

2. **Connected version with filling allowed to change.** Suppose the high phase of the seed is connected. Add high tubes of radius $r$ on parking edges of length at most 5 and toss independent fair bits for extra high balls of radius $Lr$ at the sites. The added graph is connected by sampling segments at step one using the covering bound. It intersects the old high phase almost surely by independence, positive expected intersection volume and ergodicity. It has bounded distance from every point. Per unit cube the added volume is $O(r^2)+O(L^3 r^3)$ uniformly. Choose $L$ large and then $r$ small. In each optional ball at most a fixed number of tubes intrude (for $Lr<1$), each occupying at most $C(L+1)r^3$. Thus the part outside the tubes has volume at least $c(Lr)^3$. Conditional on the graph, the expected portion there still low in the seed is at least $(1-f)c(Lr)^3$. Jensen's inequality gives a positive lower bound for the expected square of that portion. Apply conditional variance over the independent bits on disjoint fully contained balls and then average. This again gives at least volume-order variance. The construction retains connection but introduces additional branches without enforcing tetrahedral angles.

In both cases the product of the seed with the independent mixing marked process is ergodic (mixing implies weak mixing), and the output is isotropic and stationary. Apply (6) before taking large observation windows. This separates the effect of arbitrarily weak large-scale fluctuation noise from the requirement that local changes be small **uniformly**, not just on average. It is a conditional implication for the unrestricted scalar network class. Neither existence of a gapped three-dimensional amorphous seed nor robustness under arbitrary replacement of thick struts follows from it.
