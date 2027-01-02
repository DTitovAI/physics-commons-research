# Hawking mass and the hoop test without mean convexity

Denis Titov · [Physics Commons PC-22](https://openrsi.foundation/openrsi-physics/#commons/p/PC-22) · Negative result for specified geometric criteria

## 1. Questions and results

Use $G=c=1$. Work on a single spacelike slice in four-dimensional general relativity. We ask for a smooth compact embedded boundary with outward future expansion $\theta_+=0$ towards the asymptotically flat end, a marginally outer trapped surface (MOTS). A weakly outer trapped boundary has $\theta_+\le0$ everywhere. We make no assertion about the event horizon of a spacetime development.

For a smooth sphere with induced metric $h$, area $A$, outward second fundamental form $II(X,Y)=g(\nabla_X\nu,Y)$ and $H=\operatorname{tr}_h II$, put
$$
P=\operatorname{tr}_h K,\qquad \theta_\pm=P\pm H,\qquad
D=\int_S(H^2-P^2)\,dA,\qquad
m_H=\sqrt{A/(16\pi)}\,(1-D/(16\pi)).
$$
Here $K$ is the second fundamental form of the initial slice with convention $K=\tfrac12\mathcal L_n g$ for the future unit normal. In particular $-D=\int_S\theta_+\theta_-\,dA$. The test class consists of **all** smooth embedded spheres of strictly positive intrinsic Gauss curvature, with no sign condition on $H$. We do not specify a center, a common interior region, or a symmetry. The horizon question itself has no test-class restriction. Symbols $c,C$ used as constants in estimates are independent of the competitors.

Given an intrinsic circumference $C(h)>0$, let
$$
F(h)=C(h)/\sqrt{\pi A},\qquad Q_C(S)=4\pi m_H/C(h)=(1-D/(16\pi))/F(h).
\tag{1}
$$
An intrinsic rule depends only on the isometry class. The principal example $C_{\max}$ is the largest perimeter of the orthogonal planar projections of the convex Euclidean isometric realization. It tests all directions. On a round sphere of radius $r$ the circumference is $2\pi r$. The proposed condition is that some test sphere has $Q_C\ge1$. We use strict examples that also distinguish the version with a supremum.

**Theorem 1 (indistinguishable surface data).** For every smooth positively curved metric $h$ on the two-sphere there are two smooth complete nonspherical initial data sets on $\mathbb R^3$ with a regular center, compact sources satisfying the dominant energy condition (DEC), regions of contraction and an identical exact Schwarzschild end.

* In one, a strictly stable outermost MOTS has metric $h$, positive $H$ and $\theta_-<0$. There are strictly future trapped leaves immediately inside.
* In the other, no weakly outer trapped boundary exists. A strictly mean-convex sphere nevertheless has exactly the same metric $h$ and exactly the same Hawking mass $\sqrt{A/(16\pi)}$ as that MOTS. At the same fixed metric, both strictly higher and strictly lower masses are possible by varying the second data set with its end fixed.

Thus even the full intrinsic metric and the Hawking mass on one surface cannot distinguish these possibilities. In particular **every rule normalized on round spheres** admits a strict false positive on an intrinsically round test sphere. This argument alone does not decide what happens when other surfaces may also be tested.

**Theorem 2 (all competitors).** Suppose $F\ge1$ on the test metrics, $F$ is scale invariant, and at some smooth positively curved metric $\sigma$ every sequence $h_i$ of such metrics converging to $\sigma$ in intrinsic Gromov–Hausdorff distance satisfies $\liminf F(h_i)>1$. There exist data of the first kind above, with a horizon of shape $\sigma$, and a $\delta>0$ such that
$$
\sup_S Q_C(S)\le1-\delta .
\tag{2}
$$
This holds even if the supremum allows smooth **immersed** positively curved spheres, with all integrals over the domain. In that enlargement the formula is just a test functional. Enclosed regions are only needed for embedded spheres.

Consequently among scale-invariant $F\ge1$ lower semicontinuous on this metric class, the only rule giving a necessary condition at threshold one on all data with an admissible MOTS is $F\equiv1$. Indeed that rule works by testing the MOTS itself. If a rule also has round normalization and a strict shape penalty as in Theorem 2, no single constant threshold on the optimized ratio can give an equivalence. Section 7 proves the strict deficit for $C_{\max}$ directly, without requiring a continuity theorem for convex realizations.

[Issue #11793](https://github.com/OpenRSI-Foundation/physics-commons/issues/11793), [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/1adc57b371a9ea8c5467e123833442ca7d3c3b12/pc-22-hoops/proof.md), treated $C_{\max}$ with $H\ge0$ and positive intrinsic curvature. Its tilted graphs, leaf barriers and radial comparison field are used below. Its area estimate used $H\ge0$ to suppress reversed sheets. Sections 5–6 replace that step, obtain quantitative control of extra sheets, and determine the intrinsic limit. The prescribed metric, equal-mass comparison, and class of circumference rules are additional changes.

## 2. A collar with a prescribed metric

By uniformization, after a diffeomorphism and a constant scaling write $\sigma=e^{2w}\gamma$ with $\gamma$ the unit round metric and $w\le0$. For $0\le s\le1$,
$$
\kappa(e^{2sw}\gamma)=e^{-2sw}(1-s\Delta_\gamma w)>0
$$
by interpolation between $1$ and $1-\Delta_\gamma w$. The Laplacian is $\operatorname{div}\nabla$.

Use a radial distance $t$ centered at $R=1$ with $dR/dt=u(R)$, $0<a\le u\le1$. Put $\ell=\log R$. Take a smooth function $s(\ell)$ valued in $[0,1]$, equal to one on a neighborhood of $U=\{1/2\le R\le2\}$, and zero near the center and far out. It is nondecreasing on the inner transition and nonincreasing on the outer one. Make both transitions long enough that $|s_\ell w|\le1/10$. On a finite annulus containing the support and $U$ set $u=a$ and take
$$
g=dt^2+g_t,\qquad g_t=R^2 e^{2s(\ell)w}\gamma .
$$
Outside that annulus take $g_t=R^2\gamma$. The radial unit field $e=\partial_t$ is geodesic. The principal curvatures of the leaves are both $l=u(1+s_\ell w)/R$, with mean curvature $H_L=2l$.

On the inner round part choose $u=1$ near zero and smoothly nonincreasing to $a$. On the outer round part use $m=R(1-u^2)/2$ and continue $m_R=(1-a^2)\zeta(R)/2$ with a smooth cutoff $0\le\zeta\le1$ equal to one near the join and zero for large $R$. This yields $u\ge a$, nonnegative scalar curvature $4m_R/R^2$ on the round parts and a Schwarzschild end. All choices of transition radii may be fixed before taking $a$ small.

Take $K=k(2\,dt^2-g)$ with $k\ge0$ supported in the interior of $U$. The constraint densities and the restriction to any test plane with $z=g(\nu,e)$ obey
$$
16\pi\rho=\operatorname{Scal}_g-2k^2,\qquad
8\pi|J|=|2\partial_t k+2H_L k|,\qquad P=-2kz^2.
\tag{3}
$$
Indeed $K-\operatorname{tr}_g(K)g=2k\,dt^2$, so angular derivatives of $k$ do not enter its divergence. On the annulus with $u=a$, the scalar curvature is
$$
2R^{-2}\kappa(e^{2sw}\gamma)-6l^2-4\partial_t l
=R^{-2}\big[2\kappa(e^{2sw}\gamma)+O(a^2)\big].
$$
The positive curvature minimum is fixed. For the profiles below, before the local graph perturbation, $|k|\le C a/R$ and $|\partial_t k|\le C a^2/R^2$. Hence $\rho>|J|$ on this annulus for sufficiently small fixed $a$, uniformly for the small parameters in the profiles. Elsewhere $k=0$ and DEC holds. On compact subannuli the strict margin persists under small smooth metric and $k$ perturbations. The logarithmic rates of change of leaf area density and volume density along the future normal are $-2k$ and $-k$. The matter may be realized initially by dust with spatial velocity $J^\sharp/\rho$ up to the momentum convention, extended by zero off the region of positive density. Indeed the momentum has support in a compact subset of that region.

For a closed embedded boundary at a point of maximal $R$, the outward normal towards the end is $e$ and $H\ge H_L$ by tangency from inside. The traces of $K$ agree there. Thus $\theta_+(L)>0$ on every leaf excludes even a weakly outer trapped boundary. The same comparison excludes a boundary extending past a last zero of $\theta_+(L)$ if the leaves beyond it have positive expansion.

## 3. A genuine horizon and a matching surface

Let
$$
\psi=\frac{3R^2}{1+2R^2},\qquad y=\psi(2-\psi)=1-(1-\psi)^2,\qquad
\chi=\beta y,\qquad k_\lambda=(1+\lambda)a\chi/R .
\tag{4}
$$
Take $0\le\beta\le1$ smooth, supported in the interior of $U$, identically one close to $R=1$. On a smaller band away from $1$ arrange $0<\beta<1$ with angular dependence, for instance by decreasing a radial cutoff slightly with an angular bump. This ensures nonspherical data even for round $\sigma$. Indeed where $k>0$ the simple eigenline of $K$ is radial. Any rotational symmetry of the full data must preserve this line and the orthogonal leaves. On the band of complete positive-$k$ leaves a connected rotation action preserves their radial parameter (the local radial unit field is preserved, and a compact connected group has no nontrivial action by translations). Spherical symmetry would require constant $k$ on each such leaf.

For small $\lambda>0$, $1-(1+\lambda)\chi$ has two simple radial zeros near $1$ and is negative between them. This follows from the strict maximum of $y$ and $\psi_R(1)>0$. Away from the plateau it is positive for small enough $\lambda$. On $U$ the outward expansion of a leaf is $2a[1-(1+\lambda)\chi]/R$, and the inward expansion is strictly negative. Write $r=r_\lambda$ for the larger root, so $r\to1$. The outer zero is a strictly stable MOTS, since the linearized outward expansion applied to the positive constant function one is strictly positive. Equivalently, here the mixed components of $K$ vanish, the operator is $-\Delta$ plus a strictly positive constant given by the radial variation. The comparison in §2 proves outermostness. The MOTS metric is $h_*=r^2\sigma$, with $D=0$.

For the comparison data retain the same radial coordinate and exterior. Choose a nonconstant smooth function $\phi$ and set $v=-\phi$. Work inside the plateau $\beta=1$ and set, with tilt parameter $p$,
$$
W(t,x)=R(t)^2 e^{2\eta t\phi(x)},\qquad
g_t=W(t,x)\frac{h_* -p^2\,dv\otimes dv}{W(pv(x),x)} .
\tag{5}
$$
Here $x$ labels angular points. Use (5) near $t=0$, interpolating by a fixed smooth cutoff to $R^2\sigma$ within the plateau. Take the neighborhood large enough to contain all the graphs $t=pv$ for the small tilts in question. With $\tau>0$ put
$$
k=(1-\tau)a\beta/R+(H_L/2-a/R)
$$
on $U$, and zero outside. In this formula the correction vanishes on the undeformed part of $U$. First take $a$ small enough for (4) and the baseline profile $a\beta/R$, then $r$ close enough to one, then $\eta>0$ small, then the tilts and $\tau$ small. These are small perturbations in the strict margin of (3). The correction is supported where the baseline is positive, so $k\ge0$ and $H_L>0$. All leaves have strictly positive outward expansion, equal on $U$ to $2a[1-(1-\tau)\beta]/R$.

The induced metric of the graph is **exactly** $h_*$ for every $p$. At the corresponding point of the leaf, its normal has $z=1+O(p^2)$ and its mean curvature is
$$
H=H_L-p\Delta_{h_*}v+O(p^2).
$$
Indeed use the normalized gradient of $t-pv$. Its radial coefficient and its radial derivative differ from those of $e$ by $O(p^2)$. Its tangential divergence at fixed $t$ is $-p\Delta_{g_t}v+O(p^3)$, with $g_t=h_*+O(p)$ in angular norms at the graph. As $H_L=2(a/R+\eta\phi)$ there, the graph is strictly mean-convex and
$$
\theta_+=2a\tau/R-p\Delta_{h_*}v+O(p^2),\qquad
\theta_-=-4(a+\eta\phi)+O(|p|+\tau).
$$
Fix $\tau=\epsilon^2$ and vary $p$ from $-\epsilon$ to $\epsilon$. Uniformly,
$$
-D=4p\eta\int |\nabla\phi|_{h_*}^2\,dA_{h_*}+O(\epsilon^2).
\tag{6}
$$
The two ends have opposite strict signs. Continuity gives $D=0$ for an intermediate tilt, still with no weakly outer trapped boundary. At that tilt $\theta_+$ is positive somewhere by the maximum comparison, so it must also be negative somewhere since $\theta_-<0$. All ends outside the annulus are unchanged. Finally a common constant scaling $(g,K)\mapsto(c^2g,cK)$ gives the exact initially prescribed metric rather than just its shape. Both masses scale by $c$, and DEC, strict stability and the expansion signs are preserved. This proves Theorem 1.

## 4. The radial comparison on the horizon data

From now on only the data (4) are used. The ambient metric is fixed as $\lambda\downarrow0$. For a smooth immersion of a two-sphere write $\kappa_S$ for its intrinsic Gauss curvature and $K_g(TS)$ for the ambient sectional curvature. All area and degree statements refer to the parameter sphere. With $X=fe$, let
$$
 f=2a\psi/R,\qquad B=2\operatorname{div}_S X-f^2z^2-4k_0^2 z^4,\qquad
 E=\int_S[(H-fz)^2+B]\,dA.
$$
The divergence is the tangential trace of the ambient derivative. $X$ extends smoothly across the center. The divergence theorem applied to its tangent component gives $\int_S\operatorname{div}_S X=\int_S H fz$. Thus
$$
D_\lambda=E-4(2\lambda+\lambda^2)\int_S k_0^2 z^4\,dA .
\tag{7}
$$
Since $\nabla e=l(g-dt^2)$ in bilinear form notation,
$$
 B=(4fl-f^2)z^2+2(f_t+fl)(1-z^2)-4k_0^2 z^4.
\tag{8}
$$
In $U$ this is
$$
 B=\frac{4a^2}{R^2}\left[z^2(y-\chi^2 z^2)+R\psi_R(1-z^2)\right]
 \ \ge c\big[(R-1)^2+1-z^2\big].
\tag{9}
$$
Indeed $y-\chi^2 z^2\ge y(1-y)=y(1-\psi)^2$, $y$ has a positive minimum there and $R\psi_R>0$. Use the tilt term alone if $z^2<1/2$.

Off $U$, $4fl-f^2=4a\psi[2u(1+s_\ell w)-a\psi]/R^2>0$ because $\psi<3/2$. The other coefficient is $4au(R\psi_R+\psi s_\ell w)/R^2$. On the inner transition $R\psi_R/\psi=2/(1+2R^2)>1$, and on the outer one $s_\ell w\ge0$. Both coefficients have positive limits at the Euclidean center. At infinity $B\ge c(z^2/R^2+(1-z^2)/R^4)$. In the Schwarzschild region $K_g(TS)=M(3z^2-1)/R^3$ by the warped curvature formulas. Thus
$$
 f^2z^2+K_g(TS)^+ \le C(B+\mathbf1_U).
\tag{10}
$$
Here and below constants may depend on the fixed construction. No bound is claimed uniformly over all metrics $\sigma$.

## 5. Bounding the area before deciding the orientation

Let $L=|S\cap U|$, and for the geometric estimates it suffices that $\kappa_S\ge0$. With $II^\circ$ denoting the trace-free part, we claim
$$
\int_{S\cap U}|II^\circ|^2\le CE,\qquad
\left|4\pi-\int_{S\cap U}\frac{\kappa_\sigma\circ p}{R^2}\,dA\right|
 \le C(E+\sqrt{LE}).
\tag{11}
$$
Here $p$ denotes angular projection. In particular $c\le L\le C$ whenever $E$ is sufficiently small. We do not assume an area, diameter or sheet bound in (11).

Choose a smooth radial function $v_0$ agreeing with $t$ on $U$, constant near the center and near infinity, with derivatives supported within the constant-$u$ annulus. We may keep the support in the region $s=1$. Put $T=\nabla_S t$, with $|T|^2=1-z^2$. On $U$ the restriction formula gives
$$
\nabla_S^2 t=(a/R)(h-dt\otimes dt)-zII,\qquad
\Delta_S t=(a/R)(1+z^2)-Hz
=(a/R)[1-z^2+2(1-\psi)z^2]-(H-fz)z .
\tag{12}
$$
Thus $|\Delta_S v_0|^2\le C[(H-fz)^2+B]$ by (9). The same bound holds on the transition regions since $B$ is uniformly positive there and the trace is bounded by $C(1+|H|)$. Integrated Bochner on the closed surface yields
$$
\int_S|\nabla^2_S v_0|^2
=\int_S(\Delta_S v_0)^2-\int_S\kappa_S|\nabla_S v_0|^2\le CE .
\tag{13}
$$
On $U\cap\{|z|\ge1/2\}$ take the trace-free part in (12) and use $|dt\otimes dt|=1-z^2$ to obtain the first bound in (11) on that set. The rest of $U$ has area at most $CE$ by (9). There the Gauss equation gives
$$
 |II|^2=H^2+2K_g(TS)-2\kappa_S\le H^2+2K_g(TS)^+
 \le C\big[1+(H-fz)^2\big].
$$
This proves the first bound everywhere on $U$. Off $U$, the same argument with (10) gives
$\int_{S\setminus U}(|II|^2+H^2+\kappa_S)\le CE$, using $0\le\kappa_S\le K_g(TS)^++H^2/4$.

In $U$ the radial sectional curvatures vanish, and the angular one is $(\kappa_\sigma-a^2)/R^2$. Hence
$$
\kappa_S=\frac{\kappa_\sigma\circ p-a^2}{R^2}z^2+
\frac{H^2}4-\frac{|II^\circ|^2}2 .
\tag{14}
$$
The integral of $|H^2-f^2z^2|$ on $U$ is at most $C(E+\sqrt{LE})$ by Cauchy–Schwarz. After substitution, the remaining difference from $\kappa_\sigma\circ p/R^2$ is bounded in absolute value by $C(1-z^2+|R-1|)$, with the same integral bound by (9). Gauss–Bonnet gives (11). Since $0<c\le\kappa_\sigma/R^2\le C$ in $U$, absorbing $\sqrt{LE}$ gives $L\le C(1+E)$ for every $E$, and $4\pi\le C(L+E)$ gives the lower bound at small $E$.

In particular, for **any** sequence of these immersions with $\lambda_i\downarrow0$ and $D_{\lambda_i}\le o(1)$, (7) now gives
$$
0\le E_i\le o(1)+C\lambda_i L_i\le o(1)+C'\lambda_i(1+E_i).
\tag{15}
$$
Thus $E_i\to0$. This is the absorption step at which a prior bound on total area would have been circular.

## 6. Intrinsic limit and the cost of extra sheets

The following statements hold for all sufficiently small $E$, with constants for the fixed ambient metric. Write $A=|S|$.

**Global control.** Compare $g$ with the auxiliary Euclidean metric $g_0=dR^2+R^2\gamma$ using the same coordinates. The two metrics are uniformly comparable. Their connection difference $T_0=\nabla^0-\nabla^g$ is bounded on compact sets and $O(R^{-2})$ in norm at infinity, since in Cartesian coordinates the Schwarzschild correction is $O(R^{-1})$ with first derivatives $O(R^{-2})$. Consequently $|T_0|^2\le C(B+\mathbf1_U)$, including at infinity by (8). For the Euclidean immersion the norm of its second form is at most $C(|II|+|T_0|)$, by taking the Euclidean normal component of $\nabla^g_XY+T_0(X,Y)$, which kills the intrinsic tangent term. By (10)–(11) its Euclidean mean curvature has bounded squared integral. [Topping, Theorem 1.1](https://ems.press/content/serial-article-files/43164#page=2), applied to this connected Euclidean immersion, bounds its intrinsic diameter by a constant times the integral of absolute Euclidean mean curvature. Metric comparability and Cauchy–Schwarz give
$$
 \operatorname{diam}_{h} S\le C\sqrt A,\qquad \max_S R\le 2+C\sqrt A ,
$$
using $L>0$ and $|\nabla R|\le1$ for the second inequality.

Choose $R_0$ in the outer round region and a smooth nondecreasing cutoff $\xi$ zero below $R_0$ and one above $2R_0$. The tangential trace of $\nabla(\xi R e)$ is at least $2u\xi$ since $\nabla(Re)=u\,\mathrm{Id}$ there. Using the divergence identity and the exterior bound for $H$ gives
$$
 2a\,|S\cap\{R\ge2R_0\}|\le (\max_S R)\sqrt A\,C\sqrt E.
$$
The remaining area is at most $L+CE$ by positivity of $B$ on the compact region off the belt. Absorb $C\sqrt E\,A$ for small $E$ to obtain $c\le A\le C$ and a uniform diameter bound.

On this compact radial range, $\int_S (R-1)^2\le CE$. If $d=\max_S |R-1|$, a ball of intrinsic radius $d/2$ about a maximizer has $|R-1|\ge d/2$. For nonnegative curvature and diameter at most $D_*$ the relative area of a radius-$r$ ball is at least $\min(1,r^2/D_*^2)$ by Bishop–Gromov. This also follows by polar integration since the radial Jacobi factor divided by distance is nonincreasing up to the cut point and may then be set to zero. With the area lower bound this yields
$$
 \max_S |R-1|\le CE^{1/4}.
\tag{16}
$$
In particular the whole sphere is in $U$ for small $E$.

**Orientation.** Differentiating $z$ gives $\nabla_S z=(II^\sharp-(a/R)z\,\mathrm{Id})T$. The pointwise bound on $|II|^2$ in §5 and (9) give
$$
\int_S(1-z^2+|\nabla_S z|^2)\le CE .
$$
We use $\int (z-\bar z)^2\le2\operatorname{diam}(S)^2\int|\nabla z|^2$, where $\bar z$ is the area average. For completeness take minimizing segments between almost every ordered pair and bound the squared difference by the diameter times the integral of $|\nabla z|^2$ along the segment. The two halves contribute equally after integration over pairs. For the second half, in polar coordinates about the first endpoint, at distance $s$ along a segment of length $r$ use $J(r)\le (r/s)J(s)\le2J(s)$ for the Jacobi factor. Integrate $r$ from $s$ to at most $\min(2s,\operatorname{diam}S)$ before integrating $s$. Dividing the pair integral by $2A$ proves the asserted inequality.

It follows that $A(1-\bar z^2)\le CE$. Choose $b=\operatorname{sign}(\bar z)$ for small $E$. Then
$$
 \int_S(1-bz)\le CE .
\tag{17}
$$
The projection $p:S\to(\mathbb S^2,\sigma)$ has signed Jacobian $z/R^2$ for the compatible orientation. Its integer degree satisfies
$$
4\pi b\deg p=\int_S(\kappa_\sigma\circ p)\,bz/R^2\,dA=4\pi+O(\sqrt E)
$$
by (11) and (17). Hence $b\deg p=1$. This obtains the degree from curvature and the sign estimate, without assuming that an immersion bounds a region. Projection is onto, and integration without the curvature weight gives
$$
 \big|A-\operatorname{Area}(\sigma)\big|\le C\sqrt E,\qquad
 \int_{\mathbb S^2}(N(y)-1)\,dA_\sigma(y)
 =\int_S\frac{|z|-bz}{R^2}\,dA\le CE .
\tag{18}
$$
Here $N(y)$ counts preimages at regular values. We used the area formula, (16)–(17) and $\int|R-1|\le C\sqrt E$. In particular the area on the domain where $bz\le0$ is at most $CE$. A signed degree of one alone would allow three or more sheets. Estimate (18) controls their excess in the integral sense and does not assert a global graph.

**Metric convergence.** The projection is $(\min R)^{-1}$-Lipschitz, by the warped metric. In the limit $E\to0$ it increases no distance by more than $o(1)$ by (16) and the diameter bound. The domain and target have nonnegative Ricci curvature, uniformly bounded diameter and a uniform positive lower bound for unit ball volumes by the ball estimate above. Their areas agree up to $o(1)$. By the distance-nonincreasing to approximation implication of [Li and Wang, Corollary 0.1](https://arxiv.org/pdf/1310.8373#page=1), the projections are Gromov–Hausdorff approximations with error tending to zero. One may equivalently take a noncollapsed subsequential limit and apply their Theorem A to the onto volume-preserving 1-Lipschitz limit map. In particular the intrinsic limit is $\sigma$.

## 7. The optimized test and its range

If (2) failed uniformly for all sufficiently small positive $\lambda$ in (4), there would be $\lambda_i\downarrow0$ and test spheres with $Q_C(S_i)\ge1-o(1)$. From (1) and $F\ge1$ we get $D_{\lambda_i}\le o(1)$, so (15) gives $E_i\to0$ and (7) gives $D_{\lambda_i}\to0$. Thus $F(h_i)\to1$. Section 6 contradicts the assumed lower bound at $\sigma$. This proves Theorem 2, with a uniform positive gap for each fixed construction and rule. If the limiting metric was rescaled for §2, scale invariance carries the hypothesis to that representative.

**Maximum shadow.** We include a direct argument for the original circumference that needs neither the metric rigidity citation nor a continuity assertion about isometric embeddings. Use the classical Weyl embedding and convex rigidity theorems for smooth strictly positively curved spheres (see [Jasiulek and Korzyński](https://arxiv.org/pdf/1111.6523#page=1)). For the convex realization,
$$
 C_{\max}\ge\sqrt{\pi A},\qquad C_{\max}\ge 2\operatorname{diam}_h S.
$$
The projected area in direction $n$ is half the integral of $|n\cdot N|$ with $N$ the Euclidean normal. Averaging gives $A/4$, and planar isoperimetry gives the first inequality. For any two boundary points choose a plane containing both and an interior point. The shorter boundary arc of that section has length at most half its perimeter, which is bounded by that of the projection onto the plane by monotonicity of convex planar perimeter.

Take $\sigma$ to be the metric of a prolate ellipsoid with axes $(1,1,1+d)$, $d>0$ sufficiently small, up to scale. Before scaling, the meridian coefficient is $G(v)=\sqrt{\cos^2 v+(1+d)^2\sin^2 v}$ in colatitude $v$. The pole distance is $\int_0^\pi G\,dv$ since any joining curve pays that change in colatitude. Area is $2\pi\int_0^\pi G\sin v\,dv$. Consequently
$$
 2d_\sigma(N,S)=2\pi(1+d/2+O(d^2))>
 \sqrt{\pi\operatorname{Area}(\sigma)}=2\pi(1+d/3+O(d^2)).
$$
The strict inequality survives scaling. For any purported sequence above, surjectivity and length comparison give $C_{\max}(h_i)\ge 2(\min R_i)d_\sigma(N,S)$. By (16) and (18), $\liminf F(h_i)>1$, again a contradiction. This also works for any round-normalized intrinsic circumference bounded below by both quantities in the display for $C_{\max}$.

For each of these normalized rules a threshold $q\le1$ for $\sup_S Q_C\ge q$ fails as a sufficient condition by Theorem 1 on the round metric, and any $q\ge1$ fails as a necessary condition by (2). The strict examples work for $>q$ too. This does not exclude different constants for separate one-way bounds.

**The enlarged class really differs.** On the fixed cone over $\sigma$ near $R=1$, consider $t=aV(x)$ with a fixed smooth $V$. At critical points $z=1$ and $H=2a/R-a\Delta_\sigma V/R^2$ exactly. Choose a minimum with $\Delta_\sigma V>2$ and a maximum with $\Delta_\sigma V\le0$. For small $a$ the induced metric $(1+a^2V)^2\sigma+a^2 dV^2$ tends smoothly to $\sigma$ and has positive curvature, while the outward $H$ changes sign. These are admissible embedded competitors absent from the earlier test.

## 8. Context and limits

* [Gibbons, §4](https://arxiv.org/pdf/0903.1580#page=6) discusses maximum shadows. Neither the Birkhoff invariant nor an ADM-mass inequality is being identified with (1). [Mantoulidis and Schoen](https://arxiv.org/abs/1412.0382) treat prescribed horizon geometries in the time-symmetric Bartnik problem. Prescribing a horizon metric by itself is not the claim here.
* [Yoshino, Nambu and Tomimatsu](https://arxiv.org/pdf/gr-qc/0109016#page=13) already discuss how signs of null expansions affect the Hawking-mass test. [Croft, García-Moreno and Pani](https://arxiv.org/abs/2611.13266) study rotating dust numerically. The equal-data construction and estimates over all test surfaces here concern a different family of smooth initial data.
* [#214](https://github.com/OpenRSI-Foundation/physics-commons/issues/214) and [#3886](https://github.com/OpenRSI-Foundation/physics-commons/issues/3886) treat a separate plane sweep on specified null-shell cuts. No change to that certificate bound is asserted.
* The counterexamples allow the tested region to vary, including subregions of matter. A requirement to surround all matter is different. The estimates use nonnegative intrinsic curvature, and the shadow definition uses strictly positive curvature. The results do not settle the general hoop conjecture, other choices of quasi-local mass, or the future evolution. Theorem 1 is local in the measured data, while Theorem 2 addresses optimization under the stated size hypotheses.

