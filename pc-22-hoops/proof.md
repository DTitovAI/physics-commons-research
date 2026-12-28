# A Hawking-mass hoop test fails in both directions, even after optimizing over surfaces

Denis Titov · Independent researcher · [Physics Commons PC-22](https://openrsi.foundation/openrsi-physics/commons/p/PC-000022/)

## 1. One geometric formulation

Use $G=c=1$. Consider smooth complete one-ended initial data on $\mathbb R^3$, asymptotically flat with compactly supported sources satisfying the dominant energy condition. Use $K=\frac12\mathcal L_n g$ for the future unit normal, with the restriction to spatial directions understood. On a smooth embedded sphere $S$ with outward unit normal $\nu$, write

$$
 H=\operatorname{div}_S\nu,\quad P=\operatorname{tr}_S K,\quad
 \theta_\pm=P\pm H,\quad
 D(S)=\int_S(H^2-P^2)\,dA .
$$

Our three choices are as follows.

* Measure the mass of the bounded region at its boundary by the spacetime Hawking mass $m_H(S)=\sqrt{A/(16\pi)}(1-D/(16\pi))$, where $A=|S|$.
* Test **every** such sphere with $H\ge0$ and strictly positive intrinsic Gauss curvature. These conditions give an outward mean-convex enclosure and a unique Euclidean convex realization up to rigid motions (the classical Weyl embedding and rigidity theorems, see [Jasiulek and Korzyński, introduction](https://arxiv.org/pdf/1111.6523)). For each unit direction take the perimeter of the orthogonal projection of this body onto the perpendicular plane. Write $C(S)$ for the maximum of these perimeters. This uses the shadows in [Gibbons, (28)–(33)](https://arxiv.org/pdf/0903.1580). We impose the bound in **every** direction. We do not minimize a sweepout width.
* Ask whether this slice has a closed marginally outer trapped surface (MOTS), $\theta_+=0$, with orientation towards the end. As usual we mean a smooth embedded compact boundary and allow any topology. We impose no convexity test on the horizon. In our positive example the outermost MOTS itself satisfies the test-surface regularity conditions and has $\theta_-<0$.

The compactness assertion is existence of a test sphere with

$$
 Q(S)=\frac{4\pi m_H(S)}{C(S)}
     =\frac{\sqrt{\pi A}}{C(S)}\left(1-\frac{D(S)}{16\pi}\right)\ \ge 1. \tag{1}
$$

The enclosed region is free to vary, including subregions of the matter. There is no imposed center, symmetry, area radius, graphical condition or prescribed boundary. On a round symmetry sphere of radius $R$ with constant expansions this is $1+R^2\theta_+\theta_-/4\ge1$, equivalent to $\theta_+\le0$ when $\theta_-<0$. This fixes the normalization. We work with an apparent-horizon question on initial data, without drawing a conclusion about the event horizon of the development.

**Theorem.** For this formulation neither implication holds on nonspherical collapsing data.

1. There are data with $Q(S)>1$ on a strictly mean-convex nonround test sphere and **no** closed weakly outer trapped surface.
2. There are data with a strictly stable nonround outermost MOTS, with strictly future trapped leaves immediately inside, for which $\sup_S Q(S)<1$ over the whole test class.

Both examples can have the same exterior, even outside a common compact annulus, with regular center and exact Schwarzschild end. Their matter regions include a belt where the normal rate of change of tangential area is strictly negative. The inequalities also rule out *any* constant threshold for this optimized ratio as an equivalence. This concerns the specified choices of mass, hoop and horizon. It leaves other formulations open.

Here are two elementary bounds that will control arbitrary test spheres.

$$
 C(S)\ \ge\ \sqrt{\pi A},\qquad C(S)\ \ge\ 2\operatorname{diam}_{S} S. \tag{2}
$$

Indeed the projected area in direction $e$ is half the integral of $|e\cdot N|$ over the convex realization, with $N$ the outward Euclidean normal. Its direction average is $A/4$. Apply planar isoperimetry in a direction of at least average area. For the other inequality take a plane through two points of the realization and an interior point. The shorter arc of the section has length at most half its perimeter. The planar section is contained in the corresponding projection and perimeter is monotone under inclusion of planar convex bodies (integrate widths). Take the supremum of intrinsic distances.

## 2. A shared background and the constraints

Use radial distance $t$ from the leaf $R=1$, increasing outward. Write $u=dR/dt>0$ and let $\gamma$ be the unit round metric. Choose a small constant $0<a<1/4$. On a background with metric

$$
 g=dt^2+R^2\gamma,\qquad a\le u\le1 ,
$$

take $u=1$ near the center, smoothly nonincreasing down to $a$ before $R=1/3$, and $u=a$ on $[1/3,3]$. Beyond $3$ continue $m=R(1-u^2)/2$ by taking $m_R=(1-a^2)\zeta(R)/2$ with a smooth cutoff $\zeta$ equal to one near 3, in $[0,1]$ and zero after 4. Then $m_R\ge0$, $2m/R\le1-a^2$ and the end is spatial Schwarzschild with mass $M=m(4)$. The center is Euclidean. All changes below have support in the interior of the conical belt $1/3<R<3$.

Use $g=dt^2+g_t$ also after angular perturbation, and put

$$
 K=k(2\,dt^2-g),\qquad k\ge0 .
$$

Here $dt^2$ denotes the symmetric tensor $dt\otimes dt$. Take $k=0$ off the belt. If $H_L$ denotes the mean curvature of the coordinate leaf, the constraint densities satisfy

$$
 16\pi\rho=\mathrm{Scal}_g-2k^2,\qquad
 8\pi |J|=|2\partial_t k+2H_L k|. \tag{3}
$$

Indeed $\operatorname{tr}K=-k$, $|K|^2=3k^2$ and $K-(\operatorname{tr}K)g=2k\,dt^2$. The radial unit field $e=\partial_t$ is geodesic. On the unperturbed round metric $\mathrm{Scal}_g=2(1-u^2-2R u u_R)/R^2=4m_R/R^2$. With $k=a\chi(R)/R$ supported in $[1/2,2]$ for a fixed smooth nonnegative profile, the condition $\rho>|J|$ on the round belt is exactly

$$
 2(1-a^2)-2a^2\chi^2 > 4a^2|R\chi_R+\chi|. \tag{4}
$$

Take $a$ small enough for both fixed profiles used below. On compact subsets of the belt the margin persists for sufficiently small changes of the metric in $C^2$ and of $k$ in $C^1$ with $a$ fixed. Elsewhere the data obey $\rho\ge |J|$ directly. The sources vanish beyond $R=4$. If a matter realization is desired, one can prescribe dust initially with spatial velocity given by the signed physical momentum density divided by $\rho$ and rest density $\rho(1-|J/\rho|^2)$. The velocity extends by zero, since momentum is supported strictly inside the positive-density region. The logarithmic area rate on the leaves is $-2k$ and the logarithmic volume rate is $-k$.

For an arbitrary surface put $z=\langle e,\nu\rangle$. Direct restriction gives

$$
 P=-2kz^2,\qquad \theta_+(L)=H_L-2k. \tag{5}
$$

If a smooth embedded closed outer boundary has maximum $R$ at a point, it is tangent there from the inside to a leaf with the same outward normal. Its mean curvature there is at least $H_L$, by the graph second derivative test. This comparison requires no convexity. In particular a foliation by leaves of strictly positive outgoing expansion excludes all such weakly outer trapped boundaries.

## 3. False positive from a tilted surface

Take $0\le\chi\le1$, compactly supported in $(1/2,2)$ and equal to one on an open interval about $R=1$. Write $\sigma_b$ for the metric induced on the unit sphere by the linear map with axes $(1,1,1+b)$, so $\sigma_0=\gamma$. Fix a smooth nonconstant $h$ on the unit sphere, for example $(3\cos^2\vartheta-1)/2$. Put $w=-h$. First choose $\eta>0$ sufficiently small, then $\epsilon>0$ small with $\eta$ fixed, and $\tau=\epsilon^2$. Only where $\chi=1$ deform the metric. In a neighborhood of $t=0$ set

$$
 W(t,x)=R(t)^2\exp(2\eta t h(x)),\quad
 g_t=W(t,x)\,\frac{\sigma_{\epsilon^2}-\epsilon^2\,dw\otimes dw}{W(\epsilon w(x),x)}. \tag{6}
$$

Interpolate to $R^2\gamma$ by a fixed smooth cutoff in that interval, equal to one on a smaller neighborhood containing the graph $t=\epsilon w$. This is positive definite for small parameters. Put throughout the belt

$$
 k=(1-\tau)a\chi/R+(H_L/2-a/R).
$$

The correction vanishes off the deformed interval. These choices are small perturbations in (4), and $k\ge0$ since on the support of the perturbation the original $k$ was bounded below. All leaves have strictly positive $\theta_+$, equal on the belt to $2a[1-(1-\tau)\chi]/R$. There is no weakly outer trapped surface by §2.

The graph has induced metric **exactly** $\sigma_{\epsilon^2}$, since its $dt^2$ term restores the subtracted tensor. Thus its intrinsic curvature is positive, and the convex realization lies between balls of radii $1$ and $1+\epsilon^2$. In particular $C=2\pi+O(\epsilon^2)$ and $A=4\pi+O(\epsilon^2)$. It is strictly mean-convex by continuity since locally $H_L=2(a/R+\eta h)$.

At a graph point, compare with the leaf *there*. With $\Delta=\operatorname{div}\nabla$ we get

$$
 z=1+O(\epsilon^2),\quad H=H_L-\epsilon\Delta_\gamma w+O(\epsilon^2).
$$

To see this, extend the normal using the normalized gradient of $t-\epsilon w$. Its radial component differs from one by $O(\epsilon^2)$ even after a radial derivative. Its tangential divergence is $-\epsilon\Delta_{g_t}w+O(\epsilon^3)$ at fixed $t$. On the graph $g_t=\gamma+O(\epsilon)$ in the needed angular norms. Hence, uniformly,

$$
 \theta_+=-\epsilon\Delta_\gamma w+O(\epsilon^2),\qquad
 \theta_-=-4(a+\eta h)+O(\epsilon).
$$

Consequently

$$
 -D=4\epsilon\int_{\mathbb S^2}(a+\eta h)\Delta_\gamma w\,dA_\gamma+O(\epsilon^2)
    =4\epsilon\eta\int_{\mathbb S^2}|\nabla h|^2\,dA_\gamma+O(\epsilon^2)>0.
$$

The linear surplus dominates the quadratic change in shape, so $Q>1$. The sign of the outgoing expansion varies over the graph. The averaging mechanism by itself was already observed in numerical work, as discussed in §7.

These data are genuinely nonspherical. Where $k>0$ the simple eigenline of $K$ is radial, so any local spherical symmetry of the data would have its two-dimensional orbits tangent to the angular leaves. On the central leaf $k$ varies with angle. Equivalently a connected rotation group preserving the data must preserve the radial unit field there and hence the leaf foliation, and cannot act transitively on that leaf.

## 4. A nonround outermost MOTS and a comparison field

Use the same background. For a fixed small $b>0$ take $g_t=R^2\sigma_b$ on a neighborhood of $[1/2,2]$, interpolating smoothly back to $R^2\gamma$ inside the rest of the belt with a fixed radial cutoff. Write

$$
 \psi=\frac{3R^2}{1+2R^2},\qquad
 \chi=\beta(R)\,\psi(2-\psi),\qquad
 k_\lambda=(1+\lambda)a\chi/R ,
$$

where $0\le\beta\le1$ is smooth, supported in $(1/2,2)$ and equal to one near $1$. Thus $\chi$ peaks uniquely at $1$, with value one and a nondegenerate maximum, since $\psi(1)=1$ and $\psi_R(1)>0$. Choose $a$ as in (4), then $b$ sufficiently small and fixed, then $\lambda>0$ sufficiently small. Equation (3) and continuity give the energy condition.

Where $\beta$ is supported the outgoing expansion is $2a[1-(1+\lambda)\chi]/R$. It has two simple zeros near $R=1$, with strict future trapping between them. The outer zero is strictly stable since the outward normal variation with positive constant speed one gives strictly positive first variation of $\theta_+$ there. The rest of the leaves outside it have positive expansion, including the interpolation regions by smallness of $b$. The maximum comparison in §2 proves outermostness. The horizon has nonconstant intrinsic curvature since its metric is a scaled prolate ellipsoid metric. This also excludes spherical symmetry of these data.

We next rule out *all* qualifying surfaces, allowing them to move with $\lambda$. The crucial comparison uses the geometry at $\lambda=0$. Write

$$
 X=f e,\qquad f=2a\psi/R,\qquad
 B=2\operatorname{div}_S X-f^2 z^2-4 k_0^2 z^4 .
$$

Here $\operatorname{div}_S X$ traces the ambient covariant derivative over the tangent plane. The field extends smoothly across the Euclidean center. For every closed oriented test surface, the tangential divergence theorem gives $\int_S\operatorname{div}_S X=\int_S H f z$. Completing the square yields the exact identity

$$
 D_\lambda(S)=
 \int_S\left[(H-fz)^2+B\right]dA
 -4(2\lambda+\lambda^2)\int_S k_0^2 z^4\,dA. \tag{7}
$$

On a warped part, $\nabla e$ has angular eigenvalues $u/R$ and radial eigenvalue zero. Therefore

$$
 B=\frac{4a\psi(2u-a\psi)}{R^2} z^2+
    \frac{4au\psi_R}{R}(1-z^2)-4 k_0^2 z^4 . \tag{8}
$$

Indeed $\operatorname{div}_S X=f u(1+z^2)/R+u f_R(1-z^2)$. Both positive coefficients stay positive at the center by their limits. Off the support of $k_0$ use $\psi<3/2$, $u\ge a$ and $\psi_R>0$. In the two angular interpolation regions $B$ is still uniformly positive on all tangent planes, by compactness and smallness of $b$.

Write $U=\{1/2\le R\le2\}$. In $U$ the first and last terms of (8) sum to

$$
 \frac{4a^2}{R^2} z^2 \big[\psi(2-\psi)-\chi^2 z^2\big]\ge0 ,
$$

since $0<\psi(2-\psi)\le1$ and $\chi\le\psi(2-\psi)$. Hence $B\ge0$ everywhere, with zeros only at $R=1$, $z^2=1$. In particular at $\lambda=0$ the Hawking integral cannot give a strict surplus. We need a quantitative consequence that survives moving to $\lambda>0$.

Two global estimates follow from (8), with constants independent of the surface. Denote the ambient sectional curvature of the tangent plane by $K_g(TS)$. Then

$$
 f^2 z^2+\max(0,K_g(TS))\ \le\ C_0(B+\mathbf1_U). \tag{9}
$$

On compact sets this follows by the preceding bounds and bounded curvature. For $R$ large, $B\ge c_0 z^2/R^2$ with $c_0>0$. The two Schwarzschild sectional curvatures are $(1-u^2)/R^2=2M/R^3$ for an angular plane and $-u u_R/R=-M/R^3$ for a radial plane. Thus $K_g(TS)=M(3z^2-1)/R^3$, proving (9).

## 5. No competing sequence of enclosures

Suppose there is no uniform gap below one for all sufficiently small $\lambda>0$. Then $\lambda_i\downarrow0$ and there are test spheres $S_i$ with $Q_i\ge1-o(1)$. By (1)–(2), $D_{\lambda_i}\le o(1)$. Write $A_i=|S_i|$, $L_i=|S_i\cap U|$ and

$$
 E_i=\int_{S_i}\big[(H-fz)^2+B\big]\,dA .
$$

Equation (7) gives $0\le E_i\le o(1)+O(\lambda_i)L_i$. Constants below are independent of $i$.

**Area in the belt.** The continuous function $(H-fz)^2+B$ on the bundle of unit normals over $U$, minimized over $H\ge0$, can vanish only at $R=1$, $z=1$. Indeed for $z<0$ the first term costs at least $f^2z^2$. Thus the portion of $U$ with $z<1/2$ has area at most $C_1 E_i$. To bound the rest, take a compactly supported smooth field $Y=\xi(R)e$ equal to $e$ in $U$, cut off within the conical belt, $0\le\xi\le1$. The divergence theorem on the bounded region enclosed by the embedded sphere gives

$$
 \left|\int_{S_i}\xi z\,dA\right|\le\int_{\mathbb R^3}|\operatorname{div}Y|\,dV<\infty .
$$

The area where the cutoff varies off $U$ is $O(E_i)$ by strict positivity of $B$ there (use the whole compact support outside the interior of $U$). Hence $L_i\le C_2(1+E_i)$. Absorb $O(\lambda_i)E_i$ to get $L_i=O(1)$, $E_i=o(1)$ and $D_{\lambda_i}=o(1)$.

**No disappearance.** The Gauss equation and the arithmetic bound $\det\mathrm{II}_S\le H^2/4$ yield

$$
 4\pi\le\int_{S_i}[\max(0,K_g(TS_i))+H^2/4]\,dA\le C_3(E_i+L_i).
$$

The second inequality uses (9) and $H^2\le2(H-fz)^2+2 f^2 z^2$. Thus $L_i$ stays bounded away from zero. In particular every late sphere meets $U$.

**No escape.** Off $U$, (9) gives $\int_{S_i\setminus U} H^2\,dA=O(E_i)$. Put $R_i=\max_{S_i}R$. In the round exterior use $Z=\xi_\infty(R)R e$ with a smooth nondecreasing cutoff zero through $4$ and one from $5$ onward. Its tangential divergence is nonnegative and at least $2a$ for $R\ge5$, since the uncut field has derivative $u$ times the identity. Integrating and using Cauchy–Schwarz gives

$$
 2a\,|S_i\cap\{R\ge5\}|\le R_i\sqrt{A_i}\,O(\sqrt{E_i}).
$$

On $R\le5$ the area is bounded by $L_i+O(E_i)$. Also $|\nabla R|=u\le1$, so that

$$
 R_i\le 2+\operatorname{diam}_{S_i}S_i
 \le 2+C(S_i)/2\le 2+(1+o(1))\sqrt{\pi A_i}/2,
$$

by (1)–(2) and the bound on $D_{\lambda_i}$. It follows that $A_i\le O(1)+o(1)(1+A_i)$, proving uniform bounds on area, intrinsic diameter and radial extent.

**Uniform concentration.** On this fixed compact radial range the area at any fixed positive distance in $R$ from $1$ tends to zero by the gap of $B$. If $|R-1|\ge d>0$ somewhere, the intrinsic ball there of radius $d/2$ stays in $|R-1|\ge d/2$. It has area bounded below. Indeed positive intrinsic curvature gives nonnegative Ricci curvature on the sphere, so for a common upper diameter bound $D_*>0$ enlarged slightly, the relative area of such a ball is at least $\min(1,d^2/(4D_*^2))$ by [Bishop–Gromov comparison, Wei, Theorem 1.6](https://web.math.ucsb.edu/~wei/paper/VIASM.pdf#page=5). We already have a positive lower area bound. Thus $\sup_{S_i}|R-1|\to0$. The same compact lower bound for the integrand minimized over $H\ge0$ implies $z\to1$ in area measure, and $\int_{S_i}(1-z)\,dA\to0$.

**One sheet in the limit.** Eventually every $S_i$ lies in the exact warped region $g=dt^2+R^2\sigma_b$. Angular projection $p:S_i\to\mathbb S^2$ has signed area Jacobian $z/R^2$. Its degree is zero or one by embeddedness and outward orientation. To see this, integrate the pulled back area form on the boundary of the enclosed region, excising a small central ball only when the center is inside. Hence

$$
 \deg(p)\,|\sigma_b|=\int_{S_i} z/R^2\,dA=A_i+o(1).
$$

Here $|\sigma_b|$ is total area. Nonvanishing forces degree one, so $A_i\to|\sigma_b|$ and the projection is onto. Each curve on the sphere has length at least $(\min_{S_i}R)$ times the length of its projection in $\sigma_b$. Choosing preimages of the two poles gives

$$
 2\,d_{\sigma_b}(\text{north},\text{south})\le
 \liminf_i 2\operatorname{diam}_{S_i}S_i\le
 \limsup_i C(S_i)\le\sqrt{\pi|\sigma_b|}. \tag{10}
$$

This argument never assumes an enclosure is star-shaped or already a graph.

## 6. The directional obstruction

Parametrize the ellipsoid by colatitude $v$ and longitude $\phi$. Then

$$
 \sigma_b=E_b^2\,dv^2+\sin^2 v\,d\phi^2,\qquad
 E_b=\sqrt{\cos^2 v+(1+b)^2\sin^2 v}.
$$

A meridian minimizes between the poles since every connecting curve must pay at least $\int_0^\pi E_b\,dv$ in colatitude alone. The uniform Taylor expansion $E_b=1+b\sin^2 v+O(b^2)$ gives

$$
 2d_{\sigma_b}(\text{north},\text{south})
 =2\pi(1+b/2+O(b^2)),\qquad
 |\sigma_b|=2\pi\int_0^\pi E_b\sin v\,dv
 =4\pi(1+2b/3+O(b^2)).
$$

The right side of (10) is $2\pi(1+b/3+O(b^2))$, strictly smaller than the left for sufficiently small fixed $b>0$. Choose such a $b$ before taking the sequence in §5. This contradiction proves that some $\delta>0$ and $\lambda_*>0$ give $Q(S)\le1-\delta$ for **all** test spheres whenever $0<\lambda<\lambda_*$. It completes the proof.

For any proposed constant threshold $q$ in $\sup Q\ge q$, the first data set breaks sufficiency for $q\le1$, and the second breaks necessity for $q\ge1$. The same argument applies with strict threshold comparison. This does not exclude separate one-way estimates at two different constants.

## 7. Relation to earlier work and limits

The [catalog question](https://openrsi.foundation/openrsi-physics/commons/p/PC-000022/) asks for choices and an implication test. Our answer is negative in both directions for one fully specified choice. The time assertion is on a given slice. We have neither ruled out later black hole formation nor tested other masses, for example an inverse-mean-curvature-flow mass.

* [Gibbons, *Birkhoff's invariant and Thorne's Hoop Conjecture*](https://arxiv.org/abs/0903.1580) discusses the maximum shadow as well as the distinctly different Birkhoff invariant. We use the former, with Hawking mass. Our counterexamples do not disprove his proposed necessary bound for the latter with ADM mass.
* [Yoshino, Nambu and Tomimatsu, *Hoop conjecture for colliding black holes: non-time-symmetric initial data*](https://arxiv.org/pdf/gr-qc/0109016#page=13) study a Hawking-mass ratio numerically. Around their equation (25) they already identify the mixed-sign expansion product and mismatches with a common horizon. We claim no priority for that observation. Here the examples are smooth with regular center, §3 uses a barrier against **any** closed outer trapped or marginal surface, and `4–6 give a strict gap after optimization over all admissible enclosing two-spheres without symmetry restrictions on the competitors.
* [Croft, García-Moreno and Pani](https://arxiv.org/abs/2611.13266) investigate rotating dust with different mass and shape prescriptions. Our inequalities do not assess their numerical thresholds or the colliding waves of [Yoshino](https://arxiv.org/pdf/0712.3907). Other sufficient tests, including [spectral width bounds](https://arxiv.org/abs/2301.08270), use different hypotheses.
* Earlier PC-22 submissions [#214](https://github.com/OpenRSI-Foundation/physics-commons/issues/214) and [#3886](https://github.com/OpenRSI-Foundation/physics-commons/issues/3886) address a specific plane sweep in a cubic null-shell family. No constant or certificate for that problem is changed or required here.

Changing mean convexity, the domain of convex realization, or the range of regions over which one optimizes changes the test. In particular §5 uses $H\ge0$ for the oriented area estimate and positive intrinsic curvature for the uniform concentration step. The examples use strict margins for their conclusions, with no assertion of a sharp separate sufficient constant or of unbounded violations.
