# A necessary signed jump for an intermediate vortex

Extension of [Sections 7–8](../proof.md). This is a partial result for PC-727. It neither constructs a nonconstant intermediate limit nor excludes all of them.

## 1. Statement independent of the outer boundary condition

Let $v_k$ be incompressible velocities that solve stationary unforced planar Navier–Stokes smoothly, with global single-valued pressure, eventually on every fixed compact subset of $\mathbb R^2\setminus\{0\}$. Let their viscosities $\epsilon_k>0$ tend to zero. Assume the compactness properties used in Section 8. In particular the extended velocities are uniformly bounded on fixed balls for large $k$, have locally bounded $H^1$ norms, and converge strongly in $L^2_{\rm loc}$ to a globally bounded solenoidal velocity $v$ with $\nabla v\in L^2(\mathbb R^2)$. Assume single-valued stream functions $\nabla\psi_k=Jv_k$ converging locally uniformly to $\psi$, where $J(x,y)=(-y,x)$ and $\psi(0)=0$. The zero extensions in Section 8 provide these functions. Put $\omega_k=\partial_1 v_{k,2}-\partial_2 v_{k,1}$ and $\omega=\operatorname{curl}v$. Then $\omega_k\rightharpoonup\omega$ locally in $L^2$ and $v$ solves steady Euler off zero in the weak sense against solenoidal tests. The latter follows directly by passing to the limit against each fixed test.

**Proposition.** Fix any unit vector $e$ and use coordinates $(x,y)$ in the frame $(e,Je)$. Write $w=v\cdot Je$. For almost every $y$, on each connected interval of $\{x:w(x,y)\ne0\}$ the vorticity is a step function almost everywhere, with at most five consecutive constant pieces. Use the continuous one-dimensional Sobolev representative for $w$.

If $v$ is nonconstant, on a positive-measure set of such lines there is at least one genuine jump $x_*$ with

$$
-w(x_*,y)[\omega]\,(x_*,y)>0,\qquad [\omega]=\omega(x_*+,y)-\omega(x_*-,y).
\tag{1}
$$

In particular there exist a compact annulus $K$ off zero, $c,\gamma,h_0>0$ (depending on the direction and the limit) such that for every $0<h<h_0$,

$$
\int_K {\bf1}_{\{|w(z)|,|w(z+he)|>\gamma,\ -w(z)\delta_h\omega(z)>\gamma\}}
|\delta_h\omega(z)|^2\,dz\ \ge c h,\qquad
\delta_h f(z)=f(z+he)-f(z).
\tag{2}
$$

The two absolute values in the indicator must both exceed $\gamma$. This statement concerns one-dimensional traces on almost every line. It asserts neither a globally finite number of patches nor smooth boundaries of the patches. The exceptional lines may depend on $e$.

## 2. Constant labels on typical curves

Work off the value $\psi(0)$. The function $\psi$ is Lipschitz and locally in $W^{2,2}$. Apply [Bourgain, Korobkov and Kristensen, Corollaries 4.2 and 4.7](https://arxiv.org/pdf/1007.4408) on a countable exhaustion by disks, using compactly supported localizations for the whole-plane statement. For almost every value $t$, inside each disk the level consists of finitely many disjoint simple $C^1$ arcs ending on the boundary and cycles. The precise gradient on this level is continuous along it, nonzero and normal to it. Indeed, for each localization the exceptions in Corollary 4.7 have arbitrarily small measure, and the restricted gradient and function are those of a $C^1$ function outside the omitted values. We do not use regularity between levels here.

In distributions $\operatorname{div}(\omega v)=0$ off zero, by the curl of steady Euler and incompressibility. Test with $\varphi g(\psi)$ for smooth compactly supported $\varphi$ away from zero and smooth $g$. This is permissible by $H^1$ approximation because the flux is locally square integrable. Since $v\cdot\nabla\psi=0$, coarea gives
$$
\int_{\{\psi=t\}}\omega\,\frac{v}{|v|}\cdot\nabla\varphi\,d\ell=0
$$
for almost every $t$. Choose a countable dense test family on each of countably many compact regions first. Local integrability on the curves then gives the identity for all tests on the same good levels. The oriented unit tangent $v/|v|$ is continuous on each arc. Localization to a graph and testing with functions of the graph coordinate gives zero distributional tangential derivative of $\omega$. Thus $\omega$ is almost everywhere a constant on each connected component.

By global coarea,
$$
\int_{\{\psi=t\}}\frac{|\omega|^2}{|v|}\,d\ell<\infty
$$
for almost every $t$. Since $v$ is bounded, every component with nonzero label has finite length. It is closed in the plane, bounded by the length estimate, and a regular one-manifold without boundary, hence a Jordan cycle. The critical set $v=0$ has $\omega=0$ almost everywhere by Sobolev locality. All statements up to area-null sets follow from these curve statements by coarea on $\{|v|>0\}$.

## 3. Viscosity fixes the labels across nesting

Each compact cycle of a good level $t$ is isolated from the rest of that level in a sufficiently large disk. Take a thin annular neighborhood of it with closure off zero and with no other points of that level. There is a positive gap from $t$ on the two boundary curves. For a smooth cutoff $g$ equal to one near $t$ and supported within this gap, let $\eta_k=g(\psi_k)$ inside the neighborhood and zero outside. For large $k$ this is a smooth cutoff equal to one on a fixed smaller neighborhood and zero near both boundaries. It satisfies $v_k\cdot\nabla\eta_k=0$ everywhere and has bounded gradient uniformly in $k$.

For any such compact cutoff the equation for $\omega_k$ tested against $\eta_k^2\omega_k$ gives
$$
\int\eta_k^2|\nabla\omega_k|^2\le4\int|\nabla\eta_k|^2\omega_k^2.
\tag{3}
$$
Convection cancels before division by $\epsilon_k$. Hence $\omega\in H^1$ locally around the entire cycle, even though we made no such assumption. The div-curl equations now give $v\in H^2_{\rm loc}$ there and $\psi\in C^1$ with nonvanishing gradient near the cycle. For the last point, use the precise representative on the cycle, which agrees with the continuous representative on this neighborhood.

A smaller tube is foliated by regular closed levels, using a smooth vector field transverse to the original cycle. In the tube $\omega=f(\psi)$ almost everywhere by Section 2 and $f\in H^1_{\rm loc}$ in the level coordinate by regular coordinate charts. To see that $f$ is constant, set $\Phi_k=p_k+|v_k|^2/2$. The exact identity
$$
J\nabla\Phi_k=-\epsilon_k\nabla\omega_k+\omega_k v_k
$$
paired with $\nabla H(\psi_k)$ integrates to zero on the left. Here $H'=h$ is supported strictly between the bounding values of the smaller tube, and $H(\psi_k)$ is constant near each boundary for large $k$. The flux of $J\nabla\Phi_k$ is zero on each boundary separately, even if it surrounds the obstacle. Divide by $\epsilon_k$ and pass to the limit by weak $H^1$ compactness from (3) and strong local convergence of the velocities. Coarea gives
$$
\int h(t)f'(t)\int_{\{\psi=t\}\ {\rm in\ tube}}|v|\,d\ell\,dt=0 .
$$
The weight on $f'$ is strictly positive. This proves local constancy around the cycle.

Let $U$ be the open set where $\omega$ is locally $H^1$ off zero. On $U$, its gradient vanishes almost everywhere. Indeed, the nonzero values are covered up to an area-null set by the constant neighborhoods just proved, which admit a countable subcover. On the zero set use Sobolev locality. Thus on each connected component of $U$ the vorticity is constant almost everywhere. Fix this representative on $U$ and omit any further null set of level values arising from this change, by coarea.

If two disjoint good cycles are nested and either both contain the origin in their interiors or neither does, the full closed annulus between them avoids zero. It lies in $U$. To prove it, take a cutoff equal to one throughout that annulus, transitioning to zero **only on the other side** of each of its two boundaries within the respective disjoint collars. There use the two cutoffs $g_i(\psi_k)$ above, equal to one in bands along the joins and zero near the far edges. Extend by zero beyond. The result still satisfies (3) with uniformly bounded gradient, regardless of repeated values of $\psi$ in the intervening region. The two labels therefore agree, with the same constant throughout the intervening annulus. The same argument filling the inside of a single cycle is valid if its interior omits zero.

## 4. At most five pieces and the sign of a jump

Take almost every line parallel to $e$. Exclude the line through zero, and use Fubini for all area-null exceptions above. The restriction of $w$ is continuous and locally absolutely continuous, and $\partial_x\psi=-w$ on the line, in the sense that $\psi$ has this continuous one-dimensional derivative. On any compact segment $[l,r]$ inside a component of $\{w\ne0\}$, $\psi$ is strictly monotone with derivative bounded away from zero. Almost every intersection with a level is good, including agreement of the representatives and transversality. Equivalently one may discard the exceptional level values first by this strict monotonicity.

At every such intersection carrying nonzero vorticity, the level component is a Jordan cycle. It crosses the segment only once and transversely. Thus exactly one endpoint lies inside. Group the intersections by which endpoint is inside and whether the origin is inside. There are at most four groups. Any two cycles in one group are disjoint, since they have different values of $\psi$, and are nested, since their interiors share the endpoint. The open segment between their crossing points lies between these cycles. By Section 3 this entire subsegment has the same vorticity label in the chosen representative.

For clarity about ordering, cycles enclosing $l$ have their interiors on the segment to the left of their crossing, and the reverse holds for $r$. Every crossing of the first kind lies to the left of every crossing of the second kind. Otherwise the interiors would intersect, with neither containing the other endpoint, impossible for disjoint Jordan curves. For each endpoint the enclosing cycles are nested in order, so inclusion of the origin changes at most once. In addition, **a cycle omitting zero has constant vorticity throughout its interior**, by the last sentence of Section 3. Consequently a group omitting zero fills its part all the way to the corresponding endpoint.

One additional detail is needed to rule out two separate zero gaps when a group enclosing zero is present. Consider the crossings with $l$ inside and zero inside. Their hull is constant by nesting. To its left there may be a gap between this hull and the group surrounding $l$ alone. The same possibility exists on the right for cycles containing $r$ and zero. We now count the gaps carefully.

Cycles enclosing zero from opposite endpoints **cannot coexist**. They would have intersecting interiors containing zero, so one would contain the other, contradicting separation of the endpoints. Thus at most one group of crossings enclosing zero occurs, and it occupies a single interval up to null sets. With at most two constant end pieces from cycles omitting zero, this leaves at most two intervening zero pieces. Indeed any nonzero value on the remaining set would have to belong to a group already counted, up to the area-null exceptions discarded on this line. This proves the bound of five. The same bound on the whole connected interval follows by exhaustion by compact segments. If there were more than four essential transitions, some compact subsegment would already contain five of them.

On each such open interval $I$, integration by parts now gives
$$
\int_I\omega\,\partial_x w\,dx=-\sum_{x_*\in I}w(x_*,y)[\omega]\,(x_*,y).
\tag{4}
$$
At finite endpoints $w$ vanishes. At an infinite end the final constant label must be zero by square integrability of $\omega$ on the line. On $\{w=0\}$ its derivative vanishes almost everywhere. The integrals on the left of (4) are absolutely summable over the intervals for almost every line. No integrability of the total variation of all jumps across all lines is needed.

On the plane the following identity holds in the rotated coordinates:
$$
\int_{\mathbb R^2}\omega\,\partial_x w
=\int_{\mathbb R^2}|\partial_x v|^2 .
\tag{5}
$$
Indeed the difference of the two integrands is $\det\nabla v$ by incompressibility. The determinant is $\partial_x(v_1\partial_y w)-\partial_y(v_1\partial_x w)$, also distributionally by approximation. Its integral vanishes by using cutoffs on disks of radii $L,2L$, since the error is bounded by $C\|v\|_\infty\|\nabla v\|_{L^2(L<|z|<2L)}\to0$. The locally $H^1$ field extends across zero. If the right side of (5) is zero, $v$ is independent of $x$ and its global Dirichlet integral forces it to be constant. Otherwise a positive-measure set of lines has strictly positive line integral in (5), and (4) gives a jump of sign (1) on each of those lines.

For each such line, choose a jump and take $m$ sufficiently large that it is strictly inside $K_m=\{1/m\le|z|\le m\}$, $|w|>2/m$ there and $-w[\omega]>2/m$. By continuity of $w$ and the adjacent constant pieces, the integrand in (2) with $\gamma=1/m$ equals $|[\omega]|^2$ almost everywhere between $x_*-h$ and $x_*$ for all sufficiently small $h$. To avoid selecting jumps measurably, suppose no $m$ has a strictly positive lower limit in (2) after division by $h$. For each $m$ choose a sequence $h_{m,j}\downarrow0$ on which the plane quotients are summable. Then on almost every line the line quotients tend to zero along the corresponding sequences for all $m$ simultaneously by Tonelli, contradicting the preceding lower bound. This proves (2).

## 5. Consequences and the order of limits

In particular for one fixed direction it suffices to have, on every compact annulus $K$ off zero,
$$
\liminf_{h\downarrow0}\frac1h\int_K|\delta_h\omega|^2=0 .
\tag{6}
$$
This holds for $\omega$ locally in $H^{1/2}$ off zero by a cutoff and Plancherel, since $|e^{ih\xi\cdot e}-1|^2/h\le 2|\xi|$ and the quotient tends pointwise to zero. It also holds for certain highly anisotropic functions, for example a smooth cutoff times a step across $y=1$ for horizontal $e$. This example illustrates the function-space test only. Conversely (1) excludes local $W^{1,1}$ off zero by absolute continuity on lines, without a comparison of the two function spaces.

For the traction family of [Corollary 5](../proof.md), fix a subsequence converging in the physical exterior, and one $e$. Matching $a=b$ is equivalent to the following test for **every** further subsequence and choice $s_k\to\infty$, $s_k/R_k\to0$, and every compact annulus $K$ off zero:
$$
\liminf_{h\downarrow0}\frac1h\liminf_{k\to\infty}
\int_K|\delta_h\omega_k|^2=0,\qquad
\omega_k(z)=s_k\,(\operatorname{curl}w_{R_k})(s_k z).
\tag{7}
$$
For sufficiency pass to any subsequence yielding a profile. At each fixed $h$, weak local lower semicontinuity bounds the profile integral by the inner lower limit on that subsequence. Thus (6) holds and the profile is constant. Section 7 of the original proof then gives matching. For necessity the physical gradient tightness proved there when $a=b$ makes the inner limit zero on each fixed annulus and its translates for all sufficiently small fixed $h$. The nonnegative integrand in (7) has no sign cutoff. We do not pass a nonlinear indicator through weak convergence.

**Open step.** Estimate (7) has not been established from the physical data. It is essential that the scale limit come first. The result on the plane is also valid for intermediate limits of the classical Dirichlet exhaustion, but it does not suppress possible disk-scale obstructions for that exhaustion.

## 6. A stress test with exact viscous solutions

Here is a local obstruction to trying to prove (7) by purely interior estimates. This is a planar straining flow. For background on related exact shear layers in a strain field see [Bazant and Moffatt](https://web.mit.edu/bazant/www/papers/pdf/Bazant_2005_J_Fluid_Mech_MM3.pdf). We verify the formula directly and make no priority claim. In this example the **vorticity** has the error-function profile.

For $d>0$ put $\epsilon=d^2/2$ and
$$
F_d(x)=x\,\operatorname{erf}(x/d)+\frac d{\sqrt\pi}e^{-x^2/d^2},\qquad
u_d=(-x,y-F_d(x)),\qquad p=-\frac{x^2+y^2}{2}.
$$
Then $F_d'=\operatorname{erf}(x/d)$ and $\epsilon F_d''=F_d-xF_d'$. The field is divergence free and $(u_d\cdot\nabla)u_d=(x,y-F_d+xF_d')$. This verifies the full steady unforced equation, including pressure. Its curl is $-\operatorname{erf}(x/d)$. Velocities and first derivatives are uniformly bounded on compact sets as $d\downarrow0$.

On $Q=[-1/2,1/2]\times[2,3]$ and in the horizontal direction, the limiting curl is $-\operatorname{sign}(x)$. At zero the jump has size $-2$ and $w(0,y)=y>0$, exactly the sign in (1). For $0<h<1/2$ the limiting squared translation integral divided by $h$ is $4$, since the crossing strip has width $h$ and height one. More precisely, writing $D_d(h)=h^{-1}\int_Q|\delta_h\operatorname{curl}u_d|^2$,
$$
\lim_{h\downarrow0}\lim_{d\downarrow0}D_d(h)=4,\qquad
\lim_{d\downarrow0}\lim_{h\downarrow0}D_d(h)=0.
$$
These follow respectively by dominated convergence at fixed $h$, and smoothness at fixed $d$. Even a local bound on the integral of the absolute vorticity gradient would not suffice. This family has unbounded velocity and infinite Dirichlet integral over the plane and does not satisfy the exterior boundary conditions. It is not a counterexample to matching.

See [reproducible checks](control.py) and [output](control.txt) for the local example and the algebraic signs. These checks do not certify a compactness or topology argument.

## 7. A global restriction on where a jump can occur

Return to either disk exhaustion in physical variables and write $s_k$ for the intermediate radius. We have $\epsilon_k=\nu/s_k$, $\psi_k=0$ in the scaled solid, a uniform velocity bound up to radius $R_k/(2s_k)$ and a uniform enstrophy bound there. In fixed units suppose
$$
s_k^2/R_k=O(1).
\tag{8}
$$
Then $\omega$ is constant on each connected component of $\{\psi\ne0\}$. In particular, on the transverse intervals of Section 4 there is **at most one jump**, and that jump must occur at $\psi=0$. This is the stream value of the collapsed obstacle. It need not be on the same connected streamline as the obstacle.

To prove it, fix a bounded open interval $I$ with closure disjoint from zero. For a smooth $g$ supported in $I$, take $\eta_k=g(\psi_k)\chi_k$, where $\chi_k$ is radial, one up to $L_k=R_k/(8s_k)$, zero beyond $2L_k$ and $|\nabla\chi_k|\le C/L_k$. The test vanishes near the obstacle, since the stream value there is zero. Multiplying the vorticity equation by $\eta_k^2\omega_k$ and integrating by parts gives
$$
\epsilon_k\int\eta_k^2|\nabla\omega_k|^2
=-2\epsilon_k\int \eta_k\omega_k\nabla\eta_k\cdot\nabla\omega_k
+\int \eta_k\omega_k^2 v_k\cdot\nabla\eta_k.
$$
In the last term only the derivative of $\chi_k$ contributes. Hence
$$
\int\eta_k^2|\nabla\omega_k|^2
\ \le\ C_g\left(1+\frac{s_k^2}{\nu R_k}
\int_{\{L_k<|z|<2L_k,\ \psi_k\in I\}}|\omega_k|^2\,dz\right).
\tag{9}
$$
Indeed the cutoff gradient costs at most a constant times $\int\omega_k^2$ by the velocity bound and $L_k\to\infty$. The other coefficient is proportional to $1/(\epsilon_k L_k)$. Under (8) the right side is bounded. Taking $g=1$ around any prescribed nonzero level and using local uniform convergence of $\psi_k$ gives $\omega\in H^1_{\rm loc}(\{\psi\ne0\})$. Section 3 gives constancy on each component. Since $\psi$ is strictly monotone on each transverse interval, that interval meets $\{\psi=0\}$ at most once.

More generally if a point $z_0$ with $\psi(z_0)\ne0$ has no neighborhood on which $\omega$ is constant almost everywhere, the second term in parentheses in (9) must tend to infinity for **every** such $I$ containing $\psi(z_0)$. Otherwise a bounded subsequence gives the same local constancy near $z_0$. In particular this requires $s_k^2/R_k\to\infty$. The enstrophy integral in (9) is exactly the unscaled enstrophy in $R_k/8<|X|<R_k/4$ restricted to $\psi_{\rm physical}(X)\in s_k I$, using the normalization on the solid.

The unresolved regimes are now explicit. Even under (8) a jump at the obstacle's stream value is possible as far as the estimates go. On faster scales, (9) additionally leaves an unbounded weighted integral on outer strips. Small total enstrophy there without a rate would not dispose of the factor $s_k^2/R_k$.
