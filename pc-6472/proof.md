# A contracting parent selects an inflationary state at a null horizon

**PC-6472.** Denis Titov (DTitovAI), with AI assistance. The result is a conditional classical matching theorem. A separate corollary treats a conformally coupled test field. All mathematical claims below are proposed for review.

## 1. Selection principle and scope

Consider a contracting, low-curvature universe filled by two canonical scalar fields. Suppose the geometry continues through its future null end into a flat homogeneous expanding region with the same action. Require regular freely falling measurements across this end. Specifically, take a $C^2$ metric and $C^1$ fields, or take a $C^3$ metric and locally Lipschitz weak fields. The second option requires continuity of the first derivative of tidal curvature even if continuity of the scalar gradients was not assumed. No surface sources or independent junction fields are allowed.

**Claim.** For each potential in §2, within the class below there exists exactly one such history up to isometry and clock origins. The sole asymptotic matter information needed to choose the parent is a low-curvature contracting end with $|w_{\rm in}|<1/10$, where $w_{\rm in}$ is the limit of the ratio of scalar pressure to energy density. The parent end at low curvature is in the infinite past. Near the intervening null surface the parent contracts at a finite nonzero rate. The child initially inflates, has a finite past null length within its own chart, and eventually decelerates with

$$
w_{\rm out}=L_+^2/3-1.
$$

The rule fixes the two rolling fields and their velocities at any prescribed sufficiently early child epoch, the metric and the identification of generators. In the example the limiting equations of state are 0 and $1/3$. These are scalar equations of state. No material radiation production is asserted. If the metric is only $C^2$ and weak fields are allowed, a second child exists with $w_{\rm out}=0$ in that example.

**Class of histories.** Each open side is a classical, spatially homogeneous diagonal Bianchi I solution on $\mathbb R^3$ with homogeneous fields and positive mean Hubble parameter measured *away* from the join. Its outward proper clock $s$ runs down to $-\infty$ at the inner end. The mean scale factor tends to zero there. The physical future points against $s$ on the parent and along $s$ on the child. Continue each side maximally outward. The spacetime under consideration is the union of these two open regions and the smooth embedded null hypersurface separating them. There is no intervening region. The inner end is fully traversable by null rays. Every inward null geodesic continues through the separating surface at finite affine length, and a transverse approach to the surface from either side reaches its inner end. No identification of the two sets of endpoints is prescribed. In particular we do not assume that any particular null coordinates match. We first classify all sides passing the necessary free-fall test, then construct the regular coordinates and classify the possible identifications.

These hypotheses specify dynamics, symmetries, a regime in the distant past and the physical admissibility of the join. They prescribe neither a child trajectory nor a field value, velocity, generator identification or boundary vacuum. In particular there are two growing scalar modes at the hilltop. Simply requiring fields to settle there would leave extra trajectories. The assumptions about a regular extension and symmetry on **both** sides restrict the question being answered. For the basic result the potential has a tuned hilltop mass. **In §11 we allow this mass to vary and derive its necessary and sufficient value under stronger regularity, with a counterexample under weaker regularity.** We give a rule for a specified class as allowed in [PC-6472](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6472). There is no claim that all past-incomplete regions admit such an extension or that a universe sampled from some ensemble will have one.

**An operational alternative.** The [observer calculation](observer.md) gives a weaker test at the tuned mass. With a $C^2$ metric and locally Lipschitz weak fields, ask only that a single crossing freely falling timelike observer measure a differentiable matter energy density at the crossing. Continuity alone allows exactly two histories. Differentiability selects the same unique one. If the hilltop mass is also varied as in §11, the analogous sufficient test uses a common linear approximation with a remainder of order at most the squared elapsed proper time. The supplement derives the threshold where a finite derivative loses its distinguishing power.

## 2. Dynamics and a nonempty family

Use signature $(-+++)$ and $8\pi G=1$. Use a common unit of inverse time such that the hilltop Hubble parameter is $H_*=1$. Write $X=(x,y)$ and

$$
 V(X)=\frac{3\exp[-\int_0^x\ell(q)\,dq-p(x)\arctan y]}{1+\nu y^2},
 \qquad 0<\nu\le 1/2 .
$$

The functions are real analytic on the real line. Assume

* $\ell$ strictly increasing, $\ell(0)=0$, $\ell'(0)=4/3$, $\ell''(0)>0$, $\ell(-\infty)=-L_-$, $\ell(+\infty)=L_+$, $1.65<L_-<1.8$, $1.9<L_+<2.1$.
* $p(0)=p'(0)=0$, $p''(0)>0$, $0\le p\le 1/100$, $|p'|\le |\ell|/25$, $p,p'\to0$ at either infinity.

Thus $V$ is positive and bounded. The force divided by the potential is

$$
 b=-\nabla\log V=\left(\ell+p'\arctan y,\frac{2\nu y}{1+\nu y^2}+\frac{p}{1+y^2}\right).
$$

Its first component has the sign of $x$ and magnitude at least $(1-\pi/50)|\ell|$. Hence there is only one stationary point, the origin. Uniformly,

$$
 |b|^2\le B_*^2=(2.1\cdot 1.064)^2+(0.708+0.01)^2<6.
$$

For example set

$$
 A=(2+\sqrt3)/2,\quad D=(2-\sqrt3)/2,\quad k=4/(3A),\quad
 \ell=A\tanh(kx)+D\tanh^2(kx),\quad
 p=x^2e^{-x^2}/100,\quad \nu=1/3 .
$$

Then $A>2D$, $L_-=\sqrt3$, $L_+=2$ and $\ell''(0)=2Dk^2$. By concavity of the positive branch of tanh, $|\ell|\ge\sqrt3\tanh(k|x|)\ge 0.85\min(|x|,1)$, using $k>2/3$ and $\tanh(2/3)>1/2$. For $|x|\le1$, $|p'|\le |x|/50$. For $|x|>1$, $|p'|\le |x|^3 e^{-x^2}/50\le 1/50$ by maximizing at $x^2=3/2$. This verifies the remaining bounds. The same construction works with $L_-=5/3$ replacing $\sqrt3$ for a rational Taylor test.

Let $a=(a_1a_2a_3)^{1/3}$, $H=\dot a/a$, $\sigma_i=\dot a_i/a_i-H$, $\sigma^2=\frac12\sum_i\sigma_i^2$. Dots denote $s$ derivatives. The Einstein equations for these flat slices with canonical kinetic term and the field equations are

$$
 3H^2=\tfrac12|\dot X|^2+V+\sigma^2,\qquad
 \dot H=-\tfrac12|\dot X|^2-\sigma^2=V-3H^2,\qquad
 (a^3\sigma_i)^{\cdot}=0,\qquad
 \ddot X+3H\dot X+\nabla V=0 .
$$

Reversing proper time on the contracting side preserves this system.

## 3. Free fall selects one mode

Toward the inner end $H$ is bounded below by a positive constant. It is also bounded above. Indeed, once $3H^2>2\sup V$ holds it holds at earlier times and $(1/H)^{\cdot}\ge3/2$, impossible on a past half-line of $s$. Thus the constraint and $a\to0$ force every shear constant to vanish. Constant spatial rescalings put the metric in the form $-ds^2+a^2d\mathbf r^2$.

On a null ray with unit conserved spatial momentum, $|ds/d\lambda|=1/a$ and $|da/d\lambda|=H$. Einstein's equation gives the freely falling test

$$
 \operatorname{Ric}(k,k)=|\dot X|^2/a^2,\qquad k=d/d\lambda .
$$

Its boundedness implies $\dot X=O(a)$ and $X=X_*+O(a)$ since $\int_{-\infty}^s a\,ds\le a/H(s)$. In particular even the limiting comoving scalar kinetic energy vanishes, which alone does not fix the transverse energy. The field equation now gives $\ddot X\to-\nabla V(X_*)$. A nonzero limit contradicts $\dot X\to0$. Consequently $X_*=0$, $H\to1$ and $H=1+O(a^2)$.

With $z=\log a$, $v=dX/dz$, set $Y=(x,y,v_x,v_y)$, $K=3-|v|^2/2$. Eliminating $H$ gives

$$
 X'=v,\qquad v'=K(b-v),\qquad H=\sqrt{V/K}.
 \tag{1}
$$

Here a prime on a trajectory denotes $d/dz$. Conversely these equations give $d\log H/dz=-|v|^2/2$ and the full isotropic equations with $ds=dz/H$.

**Endpoint lemma.** All nonconstant regular sides are exactly two trajectories up to dilation. Write $aY_a=MY+F(Y)$ for (1) with $M$ its linearization and $F=O(|Y|^2)$ analytic at zero. At linear order the equations are $x''+3x'-4x=0$ and $y''+3y'-6\nu y=0$. The two blocks have exponents

$$
 1,-4 \quad\text{and}\quad r_\pm=(-3\pm\sqrt{9+24\nu})/2,\qquad 0<r_+<1.
$$

Thus $M$ is diagonalizable with a single eigenvector $e=(1,0,1,0)$ at exponent one, up to scale. In any eigencomponent with exponent $h$ the derivative of $a^{-h}Y_h$ equals $a^{-h-1}F_h(Y)$. It is integrable by $Y=O(a)$ and the limit is zero for $h<1$. Only $h=1$ admits a free constant. Every such trajectory therefore solves

$$
 Y(a)=Ca e+\int_0^1 t^{-M} F(Y(at))\,\frac{dt}{t} .
 \tag{2}
$$

For clarity, (2) is also an existence and uniqueness proof without an analytic ansatz. Use the norm $\sup_{0<|a|\le\delta}|Y(a)|/|a|$ on a real interval or a complex disk with holomorphic interior. On a ball of radius $R>|C||e|$ the integral has norm at most $cR^2\delta$ and Lipschitz constant at most $c'R\delta$, because $\|t^{-M}\|\le c_0/t$ and $DF=O(|Y|)$. For sufficiently small $\delta$ the map is a contraction into this ball and preserves holomorphic functions by uniform convergence of the integral. Its analytic fixed point solves the ODE by differentiation for positive $a$. Any real regular solution with this $C$ belongs to such a ball after shrinking the interval, so is its restriction. In fact the integral is $O(a^2)$. For $C=0$ the solution is constant de Sitter. Otherwise uniqueness identifies the germs as $Y_C(a)=Y_1(Ca)$, using the analytic germ at signed argument. Spatial dilation absorbs $|C|$ on the noncompact flat slices. The signs cannot be so absorbed.

The first terms, with $B=\ell''(0)/4>0$ and $E=3p''(0)/(2(10-6\nu))>0$, are

$$
 x=Ca+B C^2 a^2+O(a^3),\qquad y=E C^2 a^2+O(a^3),\qquad
 H=1-C^2a^2/4+O(a^3).
 \tag{3}
$$

Indeed the indicial factors at order two are $10-4$ and $10-6\nu$, and the forcings are $3\ell''(0)C^2/2$ and $3p''(0)C^2/2$. Use $d\log H/dz$ for the last expansion. In particular the second scalar is forced and nonconstant.

The mass tuning $V_{xx}(0)=-4$ in the chosen units matters. If both growing exponents are strictly below one, the same integral estimate with no $Ca e$ term allows only the constant side. If a second exponent equals one this argument leaves another free amplitude. Bounded comoving energy alone would miss the cutoff at one.

## 4. Which side contracts, which one exits?

In (1) the closed ball $|v|\le B_*$ is forward invariant since on its boundary $v\cdot v'=K(v\cdot b-|v|^2)\le0$. It contains the germ for all sufficiently small $a$. Thus $K$ stays uniformly positive. There is no finite-$z$ blowup as $|X'|$ is bounded and the vector field is smooth there. Both outward solutions exist up to $z=+\infty$ and $s\to+\infty$.

By (3) the sign of $x$ and $v_x$ is initially the sign of $C$, and $y,v_y$ are initially positive. Each sign persists by (1) and the strict signs of the corresponding $b_i$ in those regions. Once $|x|$ is bounded below by a positive number so is $|b_x|$. A solution of $v_i'+K v_i=K b_i$ with $K\ge K_0>0$ tracks one-sided constant bounds on $b_i$ up to an exponentially decaying transient, by the integrating factor. Hence $|x|\to\infty$. If $y$ stayed bounded it would lie eventually in a compact subinterval of $(0,\infty)$, where $b_y$ likewise has a positive lower bound, a contradiction. Hence $y\to\infty$. Now $b$ has a limit, and tracking it between arbitrarily tight constant bounds gives

$$
 v\to(-L_-,0)\ \ (C<0),\qquad v\to(L_+,0)\ \ (C>0).
$$

Both tails have $H\to0$,
$\epsilon=-\dot H/H^2=|v|^2/2\to L_\pm^2/2>1$ and $w=|v|^2/3-1\to L_\pm^2/3-1$. Conformal time has infinite outward range because $d\log(aH)/dz=1-\epsilon$ is eventually bounded above by a strictly negative constant. Curvature tends to zero there. The negative tail has $-0.0925<w_{\rm in}<0.08$ over the allowed interval for $L_-$. The positive tail has $w_{\rm out}>0.2$ and de Sitter has $w=-1$.
Consequently the remote parent condition selects $C=-1$ after spatial normalization. Near $a=0$ any nonconstant child has $\epsilon\to0$, hence an inflationary interval followed by exit. A first crossing $\epsilon=1$ exists by continuity. No monotonicity of $\epsilon$ is assumed.

## 5. The relevant past end

In the expanding patch the local expansion measured by a null or moving timelike geodesic relative to the comoving congruence is $H$. Indeed $\nabla_\mu U_\nu=H(g_{\mu\nu}+U_\mu U_\nu)$ for the unit comoving time $U$, so the directional expansion in every unit spatial direction is $H$. Equivalently for a future tangent $k$ of squared norm $-\delta$, $d(-U\cdot k)/d\lambda=-H[(-U\cdot k)^2-\delta]$. Take any $a_f>0$ in the initial inflationary interval. With unit spatial null momentum the past segment has

$$
 \Delta\lambda=\int_0^{a_f}\frac{da}{H(a)}<\infty,\qquad
 \int H\,d\lambda=a_f,\qquad H_{\rm av}\ge H(a_f)>0
$$

where integrals use positive length. For timelike spatial momentum of magnitude $P>0$ the length is $\int_0^{a_f}da/(H\sqrt{a^2+P^2})$ with the same lower bound on the average. The bound holds on all intervening subsegments. The exceptional comoving worldline has infinite length toward this end. The expansion test applies inside the child chart. Its comoving velocity field becomes singular at the join and is not a globally expanding congruence.

## 6. Constructing the extension and determining the data

Use $u=-a$ on the parent and $u=a$ on the child. On each side, separately, fix the additive conformal clock by

$$
 T(u)=-1/u+\int_0^u \frac{H(w)^{-1}-1}{w^2}\,dw,\qquad
 \zeta=T+\operatorname{sgn}(u)r,\qquad \mathbf r=r n,\quad n\in S^2 .
$$

Here $H(w)$ means the positive *outward* Hubble function in the signed variable. Equation (3) makes the integral regular. Physical future has increasing $T$ and $u$ and $dT/du=1/(u^2H)$. The metric, first in $u^2$ times Minkowski form in $(T,\mathbf r)$, becomes

$$
 g=-2H^{-1}du\,d\zeta+u^2 d\zeta^2+R^2\gamma,\qquad
 R=u(\zeta-T)=1+u\zeta+O(u^2),
 \tag{4}
$$

where $\gamma$ is the unit round metric. Each finite $\zeta$ has a collar on each side. In these one-sided coordinates the union of endpoints is $\mathbb R\times S^2$, with $\zeta$ affine on the generators. As $u\to0$ at fixed $\zeta$, $r\to+\infty$ in the two spatial charts.

**Why these coordinates apply to any proposed regular join.** We derive the collars, so their regularity and the labelling of generators need not be assumed. Take a small compact range of $\zeta$ and an angular chart. On an interior slice $|u|=u_0$ sufficiently close to zero, (4) labels a smooth family of radial null geodesics by $(\zeta,n)$. They have unit conserved momentum and affine derivative $du/d\lambda=H$ in physical future. For this fixed slice the affine duration to the end is the same for all labels. By the full-extension hypothesis each reaches the separating hypersurface as a regular geodesic. The geodesic flow in a $C^2$ spacetime depends $C^1$ on its initial data on such a segment, locally also for a short continuation. Hence the one-sided coordinate map into the proposed spacetime extends $C^1$ to the face. One can use $\int_0^u dw/H(w)$ as the signed affine parameter. The limiting pullback (4) is nondegenerate. The map consequently has invertible derivative at the face and supplies a local chart.

Distinct labels cannot give the same endpoint. Two local chart images would overlap in that same interior side, contradicting injectivity of its polar chart for $r>0$. Conversely, through any point of the separating surface take a transverse null geodesic into the side, directed away from the face. In the open patch its spatial path is a straight line of unit coordinate speed in $T$. Toward the face $a\to0$ by hypothesis, so $|T|\to\infty$ and the line has finite limiting $(\zeta,n)$. The corresponding radial collar map is continuous at that label. By uniqueness of limits it contains the given boundary point.

Finally the collar maps have all one-sided derivatives needed below. For the interior isometry $F$ from (4) to the proposed extension, with connection symbols $\Gamma$ and $\widetilde\Gamma$, respectively,

$$
 \partial_i\partial_j F^\mu
 =\Gamma^l_{ij}\partial_l F^\mu-
   \widetilde\Gamma^\mu_{\alpha\beta}(F)\partial_i F^\alpha\partial_j F^\beta .
$$

The right side extends continuously by the $C^1$ result. Integrating to the face gives $C^2$ regularity there, and iteration gives the next derivative when needed. This proves the claim about the collars for the resonant model in §§2–9. The necessity argument with variable mass in §11 uses only the affine rays before resonance is known.

Choosing $C=+1$ on the child makes $X$ and $H$ the *same analytic functions of $u$* on the two sides by (2). Then (4), including its inverse, is analytic through zero with nonzero determinant in regular angular coordinates. The equations hold through zero by continuity in these coordinates. The horizon has unit areal radius, $X=0$, $\partial_u X=(1,0)$, $\partial_u^2 X=(2B,2E)$ and $\partial_u H=0$. This proves existence with a nontrivial transverse derivative. The normalization of that derivative refers to (4).

This gives an explicit rule for entering inflation. Normalize the length scale by $|C|=1$, solve (2) by iteration with $C=1$ up to any sufficiently small $a_i>0$, and use (1) thereafter. On that slice the spatial metric is $a_i^2\delta_{ij}$, the expansion tensor is $H(a_i)$ times that metric, and the matter data are $X(a_i)$ and $H(a_i)v(a_i)$. Equivalently one can label a sufficiently early slice invariantly by small positive $\epsilon$, since $\epsilon=a^2/2+O(a^3)$ with positive derivative there. No random boundary variable remains in the class.

## 7. Necessity even with an unknown gluing

A boundary isometry for the degenerate induced metrics has the form $(\zeta,n)\mapsto(f(\zeta,n),N(n))$. It preserves the kernel foliation and $N$ is a round isometry. Absorb $N$ by the child spatial symmetry. Write $(U,V,n)$ for the child collar and $D$ for the differential identifying tangent spaces at the join. Write $D\partial_u=\alpha\partial_U+\beta\partial_V+Z$ with $Z$ angular. The sign is $\alpha>0$ since the transverse null passes from the negative half-space into the positive one. The inner product with the generator gives $\alpha f_\zeta=1$.

For any null transverse vector $k$ at the join the one-sided limit of $\operatorname{Ric}(k,k)$ is $C^2(k^u)^2$ in that side's collar by the field equations. Here $C^2$ denotes the square of the mode coefficient. Continuity for $k=\partial_u$ excludes the constant child. Normalize its amplitude to unit magnitude too. Then $\alpha=1$, so $f=\zeta+q(n)$.

The parent has signed slope $+1$. If the scalars are $C^1$, the derivative of $x$ across $k$ fixes the child slope to $+1$. For the alternative metric test, continue $k$ as an affine null geodesic. At the join all $\Gamma^u_{\mu\nu}$ vanish in (4), using $H_u(0)=0$ and $\partial_\zeta R(0)=0$. Hence $d^2u/d\lambda^2=0$ at that point, even for nonradial $k$. With signed slope $d$ and with $\dot u_\lambda=du/d\lambda$ at the join, the derivative of the measured curvature on either side is

$$
 (\nabla_k\operatorname{Ric})(k,k)
 =\frac{d}{d\lambda}|dX/d\lambda|^2
 =4B d^3(\dot u_\lambda)^3 .
$$

As $B>0$, a $C^3$ metric again forces $d=+1$ on the child. This argument does not demand analytic continuation of arbitrary data on a characteristic hypersurface.

It remains to eliminate a possible function of angle in the matching. The spacetime connection on horizon tangents follows directly from (4),

$$
 \nabla_A\partial_B=\nabla^\gamma_A\partial_B+\zeta\gamma_{AB}\partial_\zeta,\qquad
 \nabla_\zeta\partial_\zeta=\nabla_A\partial_\zeta=\nabla_\zeta\partial_A=0 .
$$

In particular these derivatives are tangent to the horizon. Comparing them on both sides by $D\partial_A=\partial_A+q_A\partial_V$ gives
$\operatorname{Hess}_\gamma q+q\gamma=0$. Thus $q=c\cdot n$ for a constant spatial vector $c$ (restrict to great circles and use value and gradient at one point). This is exactly the change of $V$ from a spatial translation of the child, since $|rn+c|-r\to c\cdot n$. That translation extends smoothly to the collar by (4), expanding in $1/r$. Remove it. The products of $D\partial_u$ with the angular directions and itself now force $Z=\beta=0$.

There is no higher-order gluing datum up to isometry. The isometries of the interiors now agree on the boundary and have matching differential. In a neighborhood of each boundary point the two maps send every sufficiently short crossing affine geodesic to the same continued geodesic by uniqueness for the geodesic equation. Equivalently use a common transverse geodesic collar obtained by varying the starting boundary point. The piecewise isometry is $C^1$ there, pulls back the metric by continuity, and gains the available differentiability from preservation of the connection on the two sides. This proves the stated uniqueness.

## 8. A weak continuation that changes the late universe

Keep the same normalized parent and take the negative branch again on the child. In the common collar use $X_1(-|u|), H_1(-|u|)$, where the subscript denotes the analytic functions of signed argument used in §6. Then $x$ has a corner, and $H$ has the same constant, linear and quadratic jets on both sides. So does $R$ in (4), since the leading integrand in $T+1/u$ is the same on both sides. The metric is $C^2$. The stress tensor is continuous since $dX\otimes dX$ (summed over the fields) has the same one-sided limits. There is no distributional layer in Einstein's equation.

In the divergence form of each field equation the only candidate delta term is the jump of $\sqrt{|g|}\,g^{u\mu}\partial_\mu X$ across $u=0$. Here $X=X(u)$ and $g^{uu}=-u^2H^2$, so this flux vanishes on both sides. This is a legitimate locally Lipschitz weak solution. Its curvature derivative jumps by magnitude $8B$ for the normalized crossing null direction, and its child has the negative-tail limiting equation of state. The analytic child and this one are physically distinct with identical parent, identical induced horizon geometry and identical values of the fields on the horizon. Thus bounded curvature and layer-free weak dynamics alone are insufficient. This separates the two stated regularity tests from the weaker one without claiming optimality among all possible regularity scales.

## 9. Global structure and geodesic completeness

On each side $T$ spans the whole real line by §§4 and 6. Put $U_0=\arctan(T-r)$, $W_0=\arctan(T+r)$. On the parent set
$(t,\chi)=(U_0+W_0,W_0-U_0)$, and on the child set
$(t,\chi)=(\pi+U_0+W_0,\pi+U_0-W_0)$. Keep $n$ fixed. These are coordinates on the unit Einstein cylinder with metric
$g_c=-dt^2+d\chi^2+\sin^2\chi\,\gamma$, using ordinary polar identifications at $\chi=0,\pi$. The parent has $t+\chi<\pi$, the child $t+\chi>\pi$. At their common face $t+\chi=\pi$, $0<\chi<\pi$. On a collar

$$
 t-\chi=2\arctan\zeta,\qquad
 t+\chi=\pi-2\arctan[1/(2T-\zeta)] .
$$

The second expression has derivative one in $u$ at zero. The conformal representation is

$$
 -\pi<t-\chi<\pi,\qquad
 g=\Omega^2 g_c,\qquad
 \Omega=\frac{|u|}{2\cos U_0\cos W_0}
        =\frac{R}{\sin\chi}
$$

with the second formula for $\Omega$ used near the face. Thus the conformal factor is positive and analytic there for the selected join.

The strip is causally convex, as $t-\chi$ is nondecreasing on future causal curves. The complete sphere $t=\pi/2$ is Cauchy. Indeed any finite cylinder time endpoint of an inextendible causal curve must be on the boundary by the causal speed bound and compactness of the sphere. A past endpoint has $t-\chi=-\pi$ and hence $t\le0$, and a future endpoint has $t-\chi=\pi$ and hence $t\ge\pi$. This also proves global hyperbolicity.

The joined metric is timelike and null geodesically complete. In either exterior direction a causal geodesic of conserved spatial momentum $P$ has infinite length since $s\to\infty$, $a\to\infty$ and $|ds/d\lambda|=\sqrt{\delta+P^2/a^2}$, with $\delta=0,1$ and $P>0$ in the null case. Inward, comoving geodesics already have infinite time. For $P>0$, the direction of $d\mathbf r/dT$ is constant with speed $P/\sqrt{P^2+\delta u^2}=1+O(T^{-2})$. Hence $r=|T|+\text{constant}+O(1/|T|)$, and $n$ has a limit. In addition $dn/dT=O(T^{-2})$ and $d\zeta/dT=O(T^{-2})$ by resolving velocity along and perpendicular to the limiting direction (the impact parameter is constant). Since $du/d\lambda=H\sqrt{P^2+\delta u^2}$ for a future tangent, the collar velocity stays bounded with nonzero transverse limit. The regular geodesic equation then gives bounded acceleration on the compact end segment, hence a limiting velocity and continuation. A transverse ray crosses only once by monotonicity of $u$ in the interiors. Horizon generators have affine $\zeta\in\mathbb R$. The same completeness argument applies to the weak alternative.

## 10. Optional corollary on the analytic history

Add a **test** massless, conformally coupled real scalar, with no backreaction. Among centered quasifree Hadamard states of the ordinary field on the entire joined spacetime, requiring just spatial translation invariance of the restriction to the parent selects a unique state. Its restriction to the child is the usual conformal vacuum. The rolling source fields in (1) remain classical. This corollary is independent of the classical selection argument.

Here are details to make explicit the role of *global* regularity. Under $g=\Omega^2 g_c$ the field transforms as $\phi_g=\Omega^{-1}\phi_c$ by conformal covariance of $\Box-R_{\rm scal}/6$. The cylinder ground state restricted to the strip, with this rescaling, is a candidate. With spherical distance $\Theta$ on $S^3$ its cylinder two-point function is

$$
 W_c=\lim_{\eta\downarrow0}
 \frac{1}{8\pi^2(\cos(t-t'-i\eta)-\cos\Theta)} .
$$

Indeed the positive frequencies are $j+1$, $j=0,1,\ldots$, since $-\Delta_{S^3}$ has eigenvalues $j(j+2)$ and the scalar curvature is 6. The projection kernel at level $j$ is $(j+1)\sin((j+1)\Theta)/(2\pi^2\sin\Theta)$ by the radial eigenfunction equation and normalization by multiplicity $(j+1)^2$ and volume $2\pi^2$. Summing after multiplication by $\exp[-i(j+1)(t-t'-i\eta)]/[2(j+1)]$ gives the displayed distribution. The modes give positivity and the canonical commutator. Restriction preserves the intrinsic commutator by causal convexity.

On either open diamond define $h=2\cos U_0\cos W_0$. There $g_c=h^2g_{\rm Mink}$ and $|u|=\Omega h$. Substitution of the compactifying coordinates gives

$$
 \cos(t-t')-\cos\Theta
 =\tfrac12 hh'\big(|\mathbf r-\mathbf r'|^2-(T-T')^2\big).
$$

To check the distributional identity also on null-related pairs, first note that the conformal field operator on this unit cylinder is exactly the minimally coupled Klein–Gordon operator with mass one. Its positive-frequency ground state is Hadamard by the ultrastatic compact-Cauchy-surface result, see [Khavkine and Moretti, §3 and Theorem 9](https://arxiv.org/pdf/1412.5945#page=40). Both flat diamonds are causally convex in the cylinder by monotonicity of $t+\chi$ and $t-\chi$. Restriction and conformal rescaling therefore give Hadamard states on the strip with its physical metric and, separately, on the two Minkowski charts. Here one uses the conformal field transformation and preservation of the microlocal spectrum condition, see [Pinamonti, Lemma 2.4](https://arxiv.org/pdf/0806.0803#page=8).

In either chart $hh'W_c$ and the ordinary Minkowski vacuum have the same commutator and differ smoothly by the argument in the next paragraph. Off the null cone the displayed trigonometric identity gives equality pointwise, including at timelike separation. The smooth difference vanishes on that dense set, so vanishes everywhere. This proves the vacuum identification without choosing a new boundary-value prescription on the light cone. The physical two-point function is the Minkowski one divided by $|u||u'|$.

For uniqueness subtract this state from any other candidate at the two-point level. The difference is a smooth bisolution. In wavefront language it is symmetric by the fixed commutator and can have only future/past oriented singular covector pairs by the Hadamard condition. Symmetry would require their oppositely ordered partners as well, so none occur. Multiplying by $\Omega\Omega'$ gives a smooth cylinder bisolution $F$ on the strip. **It extends smoothly to all cylinder times.** Take its four smooth Cauchy data on the product of the two $t=\pi/2$ spheres, allowing zero or one normal derivative in each variable. Evolve by the cylinder wave equation in each argument. These evolutions commute and give the original $F$ on the strip by Cauchy uniqueness. Smoothness with parameters also follows directly by rapid decay of smooth data in the two spherical harmonic indices.

On the parent, $hh' F$ is invariant under simultaneous spatial translation of both Minkowski arguments. Indeed it is the physical difference multiplied by $|u||u'|$, factors depending only on $T,T'$. At $T=T'=0$ we have $t=t'=0$, $\chi=2\arctan r$ and $h=2/(1+r^2)$, with the corresponding primed expressions. Also $\partial_T h=0$ and $\partial_T=h\partial_t$ on that slice. Translate both points by the same spatial vector of diverging norm. Bounded smooth cylinder data at time zero imply that $hh' F$ and all its zero/one $T,T'$ derivatives tend to zero there. Translation invariance makes them identically zero at all finite points on the slice. Since $h>0$ there, all four cylinder data vanish on the dense product of punctured spheres $(S^3\setminus\{\text{south pole}\})^2$. Smoothness fills in the missing points. Cylinder Cauchy uniqueness at zero gives $F=0$ everywhere. Quasifreeness and centering finish the proof.

This does not assert uniqueness of an arbitrary state in an isolated flat chart. Compact, complete Cauchy spheres of the extension, global Hadamard regularity and parent symmetry are doing the work.

## 11. A converse with a variable hilltop mass

The hilltop curvature can itself be tested. Here $-V_{xx}(0)/H_*^2=3\ell'(0)$. Keep the preceding hypotheses except now allow
$0<\ell'(0)=m<10/3$. Require either a $C^2$ metric **and** $C^2$ fields or a $C^4$ metric with locally Lipschitz weak fields. Use affine transverse rays with regular endpoints. Then a history with the stated distant parent exists **if and only if** $m=4/3$. In that case it is the analytic history above. Thus in this wider family the value $-V_{xx}(0)/H_*^2=4$ follows from smooth passage and nonconstant evolution. This is a compatibility condition on theories. It gives no reason for a randomly chosen potential to obey it.

To prove necessity, the first part of §3 still gives $Y=O(a)$. The positive exponent in the first block is now $\rho$ with $\rho(\rho+3)=3m$, so $0<\rho<2$. All eigenvalues are strictly below two, and coincident block eigenvalues cause no Jordan block. For each component $h$, integration of the linearized equation with $O(a^2)$ remainder gives
$Y_h=c_h a^h+O(a^2)$, where $c_h=0$ for $h<1$. If $m\ne4/3$ there is no exponent one and $Y=o(a)$.

On the parent take the radial null ray with $|da/d\lambda|=H\to1$ ending at $\lambda=0$. Its scalar derivatives tend to zero, so $C^2$ fields on a regular metric give $dX/d\lambda=O(|\lambda|)=O(a)$. For the metric-only alternative, $\operatorname{Ric}(k,k)$ is $C^2$ along the continued affine geodesic. It vanishes at zero, is nonnegative on **both** sides by the canonical stress tensor and therefore has vanishing first derivative there. Taylor's theorem gives $\operatorname{Ric}(k,k)=O(\lambda^2)$ and again $|dX/d\lambda|=O(a)$. In both cases $Y=O(a^2)$. Thus all $c_h$ vanish. Equation (2) with zero free term, in norm $\sup |Y|/a^2$, forces $Y=0$ near zero. Indeed for radius $R$ the integral divided by $a^2$ is bounded by $c R^2 a^2\int_0^1 t^{3}t^{-h_{\max}}dt$, and the Lipschitz constant is $O(R\delta^2)$. This contradicts the non-de Sitter parent. Sufficiency follows from §§3–7.

**Why extra regularity matters in this converse.** Take $\rho=7/4$, so $m=133/48$, and replace $k$ in the example by $m/A$. This only increases $k$, so the bounds still hold. Solve in $b_0=a^\rho$ instead of $a$, with linearization $M/\rho$. Its single top eigenvalue is one and the argument for (2) constructs analytic germs in $b_0$ with
$x=\pm b_0+O(b_0^2)$ and
$y=[3p''(0)/(2((2\rho)(2\rho+3)-6\nu))]b_0^2+O(b_0^3)$.
The leading velocity satisfies $v_x=\rho x+O(b_0^2)$ and
$H=1-\rho b_0^2/4+O(b_0^3)$. The global sign and tracking proof still applies. Take a negative parent and either child. In (4) $H-1$ and $R-1-u\zeta$ have convergent expansions starting at $|u|^{2\rho}=|u|^{7/2}$ on each side (integrate the series for $H^{-1}$ termwise). Both choices give a $C^3$ metric and $C^1$ fields with no layer and different child tails. Neither has $C^2$ fields or a $C^4$ metric in this example. Along the ray the leading scalar is of order $|\lambda|^{7/4}$ and the leading null Ricci is of order $|\lambda|^{3/2}$. The weaker regularity sufficient for the tuned theory cannot force the tuning from the larger family.

## 12. Relation to earlier work

* [Borde, Guth and Vilenkin](https://arxiv.org/abs/gr-qc/0110012) supply the kinematic context. The finite lengths in §5 by themselves supply no matching data. [Aguirre and Gratton](https://arxiv.org/abs/gr-qc/0301042) already studied the idea of a null boundary for inflation. Our question concerns a pair of nonstationary rolling solutions with distinct asymptotic equations of state.
* [Yoshida and Quintin](https://arxiv.org/abs/1803.07085) identify the freely falling curvature obstruction involving $\dot H/a^2$. See also [Nomura and Yoshida](https://arxiv.org/abs/2105.05642) for Bianchi I and FLRW, [Geshnizjani, Ling and Quintin](https://arxiv.org/abs/2305.01676) for regular extensions of quasi-de Sitter cosmologies and [Ferreira, Pinto-Neto and Xavier](https://arxiv.org/abs/2504.01224) on bouncing completions. [Manzano and Mars](https://arxiv.org/abs/2102.05987) give the general context for freedom in null matching. We use the curvature obstruction to classify the entire regular dynamical manifold for the two-field equations, match its surviving coefficient, remove the angular shift and predict the other tail. We make no priority claim for the curvature criterion, existence of inflationary extensions, or the use of regular null coordinates.
* [Nishii and Yoshida, §4.3, (4.26)–(4.28)](https://arxiv.org/pdf/2105.12339#page=19) obtain the growing exponent for a quadratic hilltop and the corresponding affine curvature power in a limiting single-field calculation. In our units their $|\bar\eta|$ corresponds to $m=\mu/3$, their $\gamma$ to $\rho$ of §11, and the curvature power is $2\rho-2$. Setting it to zero already gives $m=4/3$ or $\mu=4$. **Neither that exponent nor that threshold is new here.** A bounded, possibly nonzero limit at equality is consistent with their displayed power law. We use the full nonlinear equations to classify the admissible two-field germs, treat the equality case including the odd correction distinguishing the two exits, and impose a two-sided matching and distant-parent condition. The necessity and sufficiency in §11 require the stated interval and extra smoothness. The [observer calculation](observer.md) separates the finite-rate and quadratic-remainder tests.
* The background of [Guth and Vilenkin](https://arxiv.org/abs/2508.08747) and [Godet](https://arxiv.org/abs/2605.05317) concerns quantum cosmological questions with toroidal sections. [Yamada](https://arxiv.org/abs/2607.08815) proposes a small-throat prescription. [Sengupta](https://arxiv.org/abs/2612.06922) treats past completeness on closed sections without an inflaton. We work on flat noncompact halves and derive real-time data through a characteristic surface. We do not compare quantum creation probabilities.
* In the catalogue, [#11834](https://github.com/OpenRSI-Foundation/physics-commons/issues/11834) studies radiation or Casimir FLRW with perturbation states and matching, among other results ([pinned text](https://github.com/TianyuCodings/physics-commons-solutions/blob/ddd205621a0bf484059429d48c0e56734b00478b/PC-006472/README.md)). That text already describes a translation acting along de Sitter horizon generators for a torus quotient. Here §7 derives the restriction on an initially arbitrary gluing of two dynamical, noncompact patches. [#14773](https://github.com/OpenRSI-Foundation/physics-commons/issues/14773) gives a probability law at a marked spacelike bounce of a closed universe using a stationarity postulate ([pinned paper](https://github.com/alirezmota-zo/cosmological-bounce-boundary-law/blob/b807ca106b668f9b4968ae12b023b9ce31f124f6/Paper.tex)). The contribution proposed here is deterministic selection by regularity at a **null** join reached at zero flat scale factor and infinite comoving time, including the failure under weaker regularity. It is independent of those constructions.
* [Dappiaggi, Moretti and Pinamonti](https://arxiv.org/abs/0712.1770) and [their Hadamard analysis](https://arxiv.org/abs/0812.4033) treat distinguished states via cosmological horizons. The short additional argument in §10 instead uses spatial translations on the contracting patch and smooth Cauchy evolution on the cylinder. No claim of a new conformal vacuum formula is intended.

The literature comparison records the specific differences supported by the linked materials, including abstract-level comparisons. It is not a proof of historical priority. [Checks and limits](audit.md) identify the points most useful to test independently.
