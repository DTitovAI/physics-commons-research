# A curvature and shear identity across critical levels of a static AdS lapse

Denis Titov · Independent researcher · Physics Commons Problem 60

## 1. Result

Let $(M^3,g,V)$ be a smooth connected static exterior with one compact connected nondegenerate horizon $\mathcal H$, one normalized round asymptotically hyperbolic end and
$$
 V>0 \text{ in the interior},\quad V=0 \text{ on }\mathcal H,\quad
 \nabla^2 V=V(\mathrm{Ric}+3g),\quad \Delta V=3V .
$$
Use the round end hypotheses of [1, Definition 1.1] in the normalization of Problem 60. In the chart at infinity $b=dr^2/(1+r^2)+r^2 d\Omega^2$, $g-b=O_b(r^{-\alpha})$ through three covariant derivatives for some $\alpha>2$, and $V-\sqrt{1+r^2}=o_b(r^{-1})$ through one derivative. Finite radial truncations are compact. The normal points toward increasing lapse. Mean curvature is the trace of the second fundamental form and the unit sphere has Gauss curvature one.

Write $\kappa=|\nabla V|_{\mathcal H}$, $A_0=4\pi r_0^2=|\mathcal H|$ and $K_0$ for its intrinsic Gauss curvature. The horizon is spherical, as in [1, Theorem 1.5]. We give a topological argument below as well. Let
$$
 \kappa_0=\frac{1+3r_0^2}{2r_0},\quad
 w=|\nabla V|,\quad \Sigma_v=\{V=v\}.
$$
On regular levels use the induced area measure in all surface integrals and set
$$
 S(v)=\int_{\Sigma_v}|\mathring h|^2,\qquad
 G(v)=\int_{\Sigma_v}|\nabla_{\Sigma_v}\log w|^2,\qquad
 \chi(v)=\chi(\Sigma_v).
$$
These quantities sum over all components. The Euler characteristic is total, with no division by the number of components.

**Theorem.** There is an identity at arbitrary admissible surface gravity,
$$
 \boxed{\displaystyle
 4\pi\left(1-\frac{\kappa_0^2}{\kappa^2}\right)
 =\frac{1}{4\kappa^2}\int_{\mathcal H}(K_0-r_0^{-2})^2
  +\int_0^\infty\frac{2S(v)+G(v)+4\pi(\chi(v)-2)}{v^3}\,dv .} \tag{1}
$$
The integrals converge separately. There is no restriction on critical points or their degeneracy and no extra measure on critical values.

Put $t=1/\sqrt2$. Suppose the following single exterior condition holds,
$$
 \int_t^\infty \frac{\chi(v)-2}{v^3}\,dv\ \ge 0. \tag{2}
$$
For example every regular level above $t$ may be a sphere, or a union of spheres. No hypothesis on the topology below $t$ is needed. Then
$$
 \boxed{\displaystyle
 \int_{\mathcal H}(K_0-r_0^{-2})^2
 +4\kappa^2\int_t^\infty\frac{2S+G}{v^3}\,dv
 \le 16\pi(\kappa^2-\kappa_0^2).} \tag{3}
$$
In particular $\int_{\mathcal H}(K_0+3)^2\le16\pi\kappa^2$. Equality in (3), or in this last bound, characterizes Schwarzschild–AdS among systems satisfying (2). Under the stronger condition $\chi\ge2$ almost everywhere on the whole axis, the integral in (3) can be extended down to zero (equality for that extended inequality alone is not asserted to be rigid).

The known result [1] gives $\kappa\ge\kappa_0$ unconditionally, with rigidity at equality. Here (1) resolves the area gap into curvature variance, two geometric integrals and a signed topological term. Formula (3) controls the variance and exterior integrals using only the upper part of the topology. Neither (2) nor equality is assumed by Problem 60. We do not derive general uniqueness.

## 2. The critical set has zero two-dimensional measure

We include details because simply differentiating on regular intervals could lose an entire term in (1).

**Topology.** First the exterior is simply connected. Truncate at a large coordinate sphere $C$, strictly mean convex for the outward $g$-normal by the asymptotics. The truncation has the same fundamental group as $M$, also after removing the horizon. On this last space consider the optical metric $\bar g=V^{-2}g$ with $C$ included. It is complete as a length space, since the missing horizon is at infinite optical distance by its simple zero. Its universal cover with boundary is also a complete locally compact length space, hence proper. For completeness of the lift, a Cauchy sequence projects to a convergent one and its tail stays in one lift of an evenly covered small neighbourhood, using short paths between tail points.

If the group were nontrivial there would be at least two compact lifts of $C$, since $C$ is simply connected. A shortest segment from a fixed lift to the union of the other lifts exists by properness and compactness. The other lifts form a closed set with positive distance from the fixed one by local covering charts. Its interior meets no boundary component, by shortening. It is a unit-speed optical geodesic perpendicular to both lifts. The free-endpoint first and second variations apply here. Near each endpoint a minimizing curve cannot be tangent to the boundary, since in a small smooth boundary collar the distance to the endpoint component is the normal distance, realized only along the normal. The minimizing segment therefore enters transversely. Endpoint-tangent test fields can be realized by variations staying inside, by this transversality.

For $f=1/V$ the conformal change formula and the static equations give
$\overline{\mathrm{Ric}}=-2 f^{-1}\overline{\nabla}^2 f$. Indeed
$\overline{\mathrm{Ric}}=2 V^{-1}\nabla^2 V-2w^2 V^{-2}g$
and $\overline{\nabla}^2 f=-V^{-2}\nabla^2 V+w^2 V^{-3}g$.
Trace the nonnegative length index form over two parallel orthonormal transverse directions times $f$. Its interior contribution is
$$
 \int (2(f')^2-f^2\overline{\mathrm{Ric}}(\dot\gamma,\dot\gamma))\,ds
 =2[ff']_{\rm start}^{\rm end}.
$$
The boundary terms are $-\sum f^2\bar H_{\rm out}$. Since
$\bar H_{\rm out}=VH_{\rm out}-2\partial_{\nu_{\rm out}}V$
and $f'$ at the terminal and initial ends equals respectively $-\partial_{\nu_{\rm out}}V/V$ and $+\partial_{\nu_{\rm out}}V/V$, the sum is
$-\sum H_{\rm out}/V<0$. This contradiction proves the claim. In particular the manifold is orientable. For the compact truncation including the horizon, $H_1(M_{\rm tr})=0$ and $H_2(M_{\rm tr},\partial M_{\rm tr})=0$ by duality. The exact sequence gives $H_1(\partial M_{\rm tr})=0$, so the horizon is a sphere.

**Dimension of the critical set.** In the interior the Riemannian four-metric $g+V^2d\tau^2$ is Einstein with Ricci tensor minus three times the metric, by the two equations. It is real analytic in harmonic coordinates [2, Theorem 5.2]. The Killing field $\partial_\tau$ is analytic there, for instance by its Jacobi equation along radial geodesics with analytic coefficients. Its positive length is analytic. Restricting to local analytic slices transverse to that field gives analytic charts for the quotient lapse. Thus at a critical point one first derivative of $V$ vanishes with nonzero differential since $\Delta V=3V>0$. Locally the critical set lies on a connected analytic surface, the zero set of that derivative.

If the remaining derivatives vanish on a relatively open patch of the surface, they vanish on the whole local surface by analyticity. The set of critical points having such a surface neighbourhood is also closed in the critical set. Indeed a nearby such patch contained in a new surface chart is relatively open in the new surface by equality of dimensions, so the analytic argument applies there too. All critical points lie in a compact interior region, by nondegeneracy and the asymptotics. Any such surface component would therefore be closed and embedded. It separates the simply connected exterior, since a path connecting the two local sides off the surface would give a loop with odd mod-two intersection. The component away from the unique end has compact closure. Integrating $\Delta V=3V$ over it gives a strictly positive volume integral, whereas the boundary flux is zero on the critical surface and nonpositive on any horizon boundary. This is impossible.

Consequently in every surface chart some remaining analytic derivative is nontrivial. Its zero set has surface measure zero. One elementary proof uses the first nonzero derivative at each zero and covers the zero set by countably many regular zero curves of derivatives of various orders. Hence the critical set has $\mathcal H^2$ measure zero.

## 3. The flux on the whole lapse axis

The trace gives scalar curvature $-6$. On a regular level let $\nu=\nabla V/w$, $h$ its second fundamental form and $H=\mathrm{tr}\,h$. Define
$$
 Y(v)=-\int_{\Sigma_v}\frac{\nu(w)}v,\qquad D(v)=\frac{4\pi-Y(v)}{v^2}.
$$
The lapse equation gives $\nu(w)=3v-Hw$ and
$\mathrm{Ric}(\nu,\nu)=-Hw/v$. Thus $Y$ integrates the ambient tangential sectional curvature $-3+Hw/v$. The Gauss equation gives
$$
 Y=2\pi\chi-\tfrac14\int_{\Sigma_v}H^2+\tfrac12 S. \tag{4}
$$

To continue $Y$ through singular levels put $w_\eta=(w^2+\eta^2)^{1/2}$. By Bochner's identity, the drift term cancels exactly,
$$
 \mathrm{div}\left(\frac{\nabla w_\eta}V\right)
 =\frac{|\nabla^2V|^2-|\nabla w_\eta|^2}{Vw_\eta}\ge 0.
 \tag{5}
$$
Indeed $\mathrm{Ric}(\nabla V,\nabla V)+3w^2=\nabla^2 V(\nabla V,\nabla V)/V$. On compact interior slabs $|\nabla w_\eta|\le|\nabla^2V|$, with almost everywhere convergence to $\nabla w$. Therefore the limit divergence is a nonnegative Radon measure. Locally its mass on a ball of radius $s$ is bounded by $C s^2$, by testing against a cutoff supported on the doubled ball with gradient at most $C/s$ and using the locally bounded vector field. Section 2 shows that this measure has no critical part. On the regular set its density is
$$
 \frac{w}{V}\left(|h|^2+|\nabla_{\Sigma}\log w|^2\right)
$$
since the Hessian has tangential block $wh$ and mixed block $\nabla_{\Sigma}w$.

For regular endpoints $0<l<r$, integrate (5) and pass to the limit. The boundary collars are regular, so the fluxes converge smoothly there and the limiting measure gives the endpoints zero mass. By coarea on the regular set,
$$
 Y(l)-Y(r)=\int_l^r
 \frac{\tfrac12\int_{\Sigma_v}H^2+S(v)+G(v)}v\,dv. \tag{6}
$$
Critical values have measure zero by Sard. Notice that the preimage of those values in the regular region contributes zero by coarea too. This proves that $Y$ extends uniquely as a locally absolutely continuous nonincreasing function on the positive axis. In particular no change of the number of components introduces a flux jump. Equations (4) and (6) imply local integrability of $\chi$ and give
$$
 v^3 D'(v)=2S(v)+G(v)+4\pi(\chi(v)-2)
 \quad\text{almost everywhere}. \tag{7}
$$

## 4. Both endpoints

The horizon is totally geodesic by $\nabla^2 V=0$ there, and the same equation on a mixed pair makes $\kappa>0$ constant. In normal distance $s$ to the horizon, $V=\kappa s+O(s^3)$. Write $\gamma$ for the horizon metric. For the nearby equidistant surfaces, the Riccati equation and the three-dimensional curvature decomposition yield
$$
 \partial_s h|_0=-R_{\nu\,\cdot\,\nu\,\cdot}
   =K_0\gamma-\mathrm{Ric}_{\rm tan}.
$$
Here $\mathrm{Ric}_{\nu\nu}=-3-K_0$ at $s=0$. On the other hand differentiating the tangential static equation at $s=0$ gives $\partial_s h|_0=\mathrm{Ric}_{\rm tan}+3\gamma$. The tangential Hessian within the equidistant surface is $O(s^3)$ since $\kappa$ is constant. Thus $\partial_s h|_0=(K_0+3)\gamma/2$. Actual lapse levels are graphs $s=v/\kappa+O(v^3)$ with the same estimate in tangential derivatives by smoothness. Consequently
$$
 h=\frac{v}{2\kappa}(K_0+3)\gamma+O(v^2),
 \quad w=\kappa+O(v^2),\quad S+G=O(v^4).
$$
They are spheres. Equation (4) now gives
$$
 D(0+)=\frac{1}{4\kappa^2}\int_{\mathcal H}(K_0+3)^2
 =4\pi\frac{\kappa_0^2}{\kappa^2}
 +\frac{1}{4\kappa^2}\int_{\mathcal H}(K_0-r_0^{-2})^2. \tag{8}
$$
The second equality uses Gauss–Bonnet.

At large $v$ the end assumptions imply that the levels are graphs $r=\sqrt{v^2-1}+o(v^{-1})$ with positive radial derivative of $V$ tending uniformly to one. Indeed the angular derivative of the lapse error in the unit spherical metric is $o(1)$ by the assumed first derivative estimate. The area is $4\pi v^2(1+o(1))$. Sectional curvatures tend uniformly to $-1$ by metric decay through two derivatives. The ambient interpretation of $Y$ gives $D(\infty)=4\pi$. No separate second-derivative assumption on the lapse error is needed. The topology correction vanishes near both endpoints. Positivity of $2S+G$ and (7) then guarantee convergence at infinity. Integrating proves (1).

## 5. The exterior threshold and rigidity

Under (2), (7) implies
$$
 D(t)+\int_t^\infty (2S+G)v^{-3}\,dv\le4\pi.
$$
Thus $Y(t)=4\pi-t^2D(t)\ge2\pi$. Monotonicity from (6) gives $Y(v)\ge2\pi$ for every smaller positive $v$. If $\chi\ge2$, the right side of (7) is nonnegative. Otherwise $\chi\le0$ since regular levels are closed orientable surfaces. In this case (4) gives the exact expression
$$
 2S+G+4\pi(\chi-2)
 =4(Y-2\pi)-4\pi\chi+\int_{\Sigma_v} H^2+G\ \ge0. \tag{9}
$$
Hence $D(0+)\le D(t)$, which proves (3) by (8). In particular, if the horizon violates the stated curvature bound, (2) must fail in the outer region. In the Morse case with finitely many critical points, the left side of (2) is
$$
 -\sum_{p:V(p)>t}(-1)^{\mathrm{index}(p)}
 \big(t^{-2}-V(p)^{-2}\big).
$$
Indeed a handle of index $j$ changes the boundary Euler characteristic by $2(-1)^j$, using the boundary formula for compact three-manifolds, and the final level is a sphere. This interpretation is optional.

Equality in (3) forces equality throughout the low interval. In particular $S=G=0$ in a full regular collar of the horizon by continuity and (7). Equality in the curvature bound alone has the same consequence. The lapse gradient norm is constant on each connected collar level. Hence $w=w(v)$ and $H=(3v-w\,dw/dv)/w$ too is constant there. The levels are umbilic and their metrics evolve by $\partial_v\gamma_v=(H/w)\gamma_v$. By the expansion of $H/v$ the horizon has constant intrinsic curvature, positive by Gauss–Bonnet. In normal distance the collar is
$$
 g=ds^2+r(s)^2d\Omega^2,\qquad V=V(s).
$$
The radial static equation and the lapse trace imply $r''V=r'V'$, so $r'=cV$ with $c>0$ by the positive first variation of $H$ at the horizon. Scalar curvature $-6$ gives $2rr''=1+3r^2-(r')^2$. Thus $r(1+r^2-(r')^2)$ is constant and
$$
 (r')^2=1+r^2-2m/r,\qquad m=(r_0+r_0^3)/2,\qquad r''=r+m/r^2>0. \tag{10}
$$

For clarity, this collar conclusion is global. Extend the horizon normal geodesics in the exterior. For positive distance the metric, lapse, geodesics and their Jacobi fields are analytic in the distance parameter by the interior analyticity above (the quotient metric is analytic by orthogonal projection on local analytic slices). Consequently $V$ along each ray and the inner products of the angular Jacobi fields agree throughout their common interval with (10) and $V=r'/c$. The model exists for all $s>0$ since $ds/dr$ is of order $1/r$ at infinity. No ray can hit the horizon again at finite positive distance, by positivity of the model lapse. It cannot escape to the end at finite distance by metric decay. Hence these rays define a local isometry on the whole open cylinder with the model metric, with no focal degeneracies. It is proper into the interior, since its lapse tends uniformly to zero and infinity at the respective ends. A proper local diffeomorphism onto a connected target has open and closed image and is a covering. Its degree is one by the original collar and strict increase of the model lapse. Finally $|\nabla V|/V\to1$ alone would not fix the lapse scale. Instead compare the intrinsic area $4\pi r^2$ of its levels with $4\pi v^2(1+o(1))$ from Section 4, using $r/v\to c$ from (10). This forces $c=1$.

Conversely every Schwarzschild–AdS exterior has $S=G=0$, $\chi=2$, $Y=4\pi(1-v^2)$ and $D=4\pi$, so the equalities are attained for every model radius.

## 6. Scope

The obstacle is twofold. The signed term in (1) need not have a useful sign by topology alone. Even on a sphere foliation, the positive variance and shear in (1) fit a strictly positive area gap. Proving a reverse inequality that forces this gap to vanish requires a separate argument. The result here supplies neither that step nor the full Lean classification.

References [1] and [2] and a comparison with earlier results are in [sources.md](sources.md).

## Appendix. Independent test geometries

The file [check.py](check.py) includes non-spherical local tests to avoid checking only cases where both positive integrands vanish. They are not counterexamples or new candidate exteriors. Write $F=r^2-1/r$ for $r>1$, and take
$$
 g=dr^2/F+F\,d\theta^2+r^2dy^2.
$$
The three sectional curvatures are $-F''/2,-F'/(2r),-F'/(2r)$ by differentiating the two warping factors $\sqrt F,r$ in distance $ds=dr/\sqrt F$. With $V=r$ and both directions periodic, the principal curvatures are $F'/(2\sqrt F),\sqrt F/r$, the area per unit period product is $r\sqrt F$, and $Y=-F'\sqrt F/2$ per unit product. Here $\chi=0$. The test compares (4), (6) and the derivative of $-Y/v^2$ with the nonzero shear. If the shrinking circle is given its smooth period $4\pi/3$, the limiting flux is zero at $r=1$.

With $V=ry$ and $y>0$ locally, $w^2=1+Fy^2$. The orthonormal Hessian entries are $yF'/2,yF'/2,yF/r$ on the diagonal and zero off it. The static equations follow by substitution. The direct coordinate expression
$$
 \frac Vw\,\mathrm{div}(\nabla w/V)
 =\frac{F w_{rr}+(F'+F/r)w_r+w_{yy}/r^2}{w}
 -\frac{Fy w_r+w_y/r}{ry w}
$$
is compared with $|h|^2+|\nabla_{\Sigma}\log w|^2$ computed by projecting those Hessian entries along the normal with components $(\sqrt F y,0,1)/w$. This tests the coefficient of the mixed term. The model is local and its levels here are not used in a Gauss–Bonnet calculation.
