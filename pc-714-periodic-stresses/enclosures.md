# A convergent outer enclosure of periodic Reynolds stresses from initial moments

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
[PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714) · Developed with OpenAI Codex.

## 1. Precise target

Work on the three-torus of period $2\pi$ using **normalized** volume. Fix $T,\nu,R>0$. Consider all probability laws on unforced Leray–Hopf paths starting with a prescribed law $\mu$ on the solenoidal $L^2$ ball of radius $R$. We use weakly continuous representatives. Require the energy inequality from zero and from almost every other starting time to all later times. Suppose this class is nonempty. We do not assume uniqueness or impose a model for unresolved scales.

**Theorem.** For this class there are finite polynomial optimization problems giving certified upper and lower bounds for any fixed scalar test in the list below. At every level their input consists of finitely many joint moments of the **initial** Fourier coefficients, the initial mean square norm and the constants $T,\nu,R$. The two endpoints converge separately to the true maximum and minimum over the trajectory laws. If a test has a unique value, the bounds shrink to that value. No hypothesis from the [branching argument](periodic.md) is used.

Tests include:

* the mean Reynolds stress $\mathcal R=\mathbb E(u\otimes u)-(\mathbb E u)^{\otimes 2}$ against prescribed time-polynomial and spatial trigonometric-polynomial tensors, and the corresponding two-point correlation or covariance,
* arbitrary fixed finite sets of modes at given times, their second moments and two-time correlations, in particular any fixed shell energy,
* each fixed mode's nonlinear energy input against a prescribed polynomial time weight, hence transfer across any fixed spectral cutoff.

For simplicity we give constants for tests of supremum norm at most one (Frobenius norm for tensors). Multiply by the test norm otherwise. Piecewise polynomials with fixed breakpoints also work. Continuous tests can be treated by uniform approximation with the corresponding norm error. These are weak or filtered observables. No pointwise value of a general $L^2$ velocity is needed.

The ensemble viewpoint is classical, see [Foias, Rosa and Temam](https://arxiv.org/abs/1111.6257). For a different optimization approach to bounding dynamical observables see [Fantuzzi and Goluskin](https://arxiv.org/abs/1907.10997). The argument here uses outer sets of admissible approximate paths, including an averaged two-time energy inequality. A Galerkin solver converging to some weak solution would not by itself establish both sharp endpoints over all such laws.

## 2. The finite set

Write $u_k$ for the vector Fourier coefficient. Put
$$
 N_k(u)=-iP_k\sum_{p+q=k}(k\cdot u_q)u_p,\qquad
 \dot u_k=-\nu|k|^2u_k+N_k(u).
$$
Here $P_k$ is orthogonal projection onto $k^\perp$, and $N_0=0$. Absolute convergence for each $k$ follows by Cauchy–Schwarz. On the radius-$R$ ball,
$$
 |N_k(u)|\le |k|R^2,\qquad
 |N_k(u)-N_k(v)|\le2|k|R\|u-v\|_2.
 \tag{1}
$$
Write $e(u)=\|u\|_2^2$, $d(u)=\|\nabla u\|_2^2$, $D=R^2/(2\nu)$. Then $\int_0^T d(u)\le D$ and every mode is Lipschitz with constant $L_k=\nu |k|^2R+|k|R^2$.

For an integer $M\ge2$, let $h=T2^{-M}$ and $t_i=ih$, $0\le i\le 2^M$. Keep modes $|k|\le M$ using a Euclidean ball. Define
$$
 \eta=h(2M+1)^2(\nu M^2 R+M R^2),\qquad b=4\nu T M^2R\eta .
$$
An admissible array consists of coefficients at the nodes, linearly interpolated in time as $y$, and a scalar $r$. Extend missing modes by zero. Require reality, solenoidality and:

1. $e(y(t_i))\le R^2$, $e(y(0))\le r\le R^2$, and $|y_k(t_{i+1})-y_k(t_i)|\le hL_k$.
2. For every node $t_i$ and $|k|\le M/2$,
$$
 \left|y_k(t_i)-y_k(0)-\int_0^{t_i}[-\nu|k|^2 y_k+N_k(y)]\,dt\right|
 \le T(\nu|k|^2+2R|k|)\eta +4|k|D/M^2 .
 \tag{2}
$$
3. For all $t_i$,
$$
 e(y(t_i))+2\nu\int_0^{t_i} d(y)\,dt\le r+b.
 \tag{3}
$$
4. For all grid points $0\le a<a'\le t_i$, writing $l=a'-a$,
$$
 l e(y(t_i))+2\nu\int_a^{a'}\!\int_s^{t_i}d(y(t))\,dt\,ds
 \le \int_a^{a'} e(y(s))\,ds+l(b+2R\eta)+D/M^2 .
 \tag{4}
$$

Each condition is a finite polynomial inequality (use squared moduli when needed). Time integrals are exact integrals of piecewise polynomials. The set is compact. Optimize over probability laws on it satisfying
$$
 \mathbb E r=\int\|a\|_2^2\,d\mu(a),\qquad
 \mathbb E P(y(0))=\int P(a)\,d\mu(a)
 \tag{5}
$$
for all real coordinate monomials in the retained initial modes of degree at most $M$. Here $a$ in (5) denotes an initial field. Evaluate each desired statistic using $y$ before adding the safety margins of §3.

This is finite-dimensional. Take as features $r$, the monomials in (5), and all monomials through degree three in the nodal coordinates. The objective depends only on the expectations of these features, even for products of means. A point of the convex hull in dimension $m$ is a combination of at most $m+1$ points by Carathéodory, and the hull of this compact image is closed. We can thus optimize over that many arrays and nonnegative weights summing to one. With algebraic inputs and coefficients, real quantifier elimination gives certified endpoints or arbitrarily accurate outward rounding. For computable real data one can use shrinking rational outer intervals for moments and objectives. For the physical constants one may use fixed algebraic data, or include their common values as variables in shrinking positive rational intervals with denominators bounded away from zero. Time can then be normalized by $t/T$. Exact feasibility for unknowable real inputs is not assumed.

## 3. Why the finite bounds are safe

Let $P_M$ here mean Fourier truncation and set $y(t_i)=P_M u(t_i)$, $r=e(u(0))$ on every actual path. By the Lipschitz bounds and mode count,
$$
 \|y-P_Mu\|_{L^\infty_tL^2_x}\le\eta,\qquad
 \|u-y\|_{L^2_{t,x}}\le E_M:=\sqrt{T\eta^2+D/M^2}.
 \tag{6}
$$
The second claim uses orthogonality and integrated dissipation. In a missing pair of the convolution for $|k|\le M/2$, both frequencies exceed $M/2$. The integral of its full omitted sum in absolute value, including the multiplier, is at most $|k|\int\sum_{|p|>M/2}|u_p|^2\le4|k|D/M^2$. This proves (2) with (1).

Interpolation within the ball gives $|e(y)-e(P_Mu)|\le2R\eta$ and $|d(y)-d(P_Mu)|\le2M^2R\eta$. Dropping positive tails on the left of the actual energy inequality gives (3). Integrate the actual inequality from almost every $s\in[a,a']$ to $t_i$. The missing initial energy on the right integrates to at most $D/M^2$. These bounds give (4). Thus pushforward of any actual law is feasible.

For each statistic subtract the following margin from its minimum and add it to its maximum:

* A tested Reynolds stress or equal-time two-point covariance has margin $4R\sqrt T E_M$. In $L^1_{t,x}$, replacing the second moment costs at most $2R\sqrt T E_M$ by Cauchy–Schwarz in space and time, and the product of means costs at most the same by Jensen. The proof on the product of two spatial domains is identical. An uncentered second moment needs only half the margin.
* For retained modes at arbitrary times the coefficient error is at most $\eta$ on each realization. A product of two such modes costs at most $2R\eta$ even at different times, and a centered covariance at most $4R\eta$. At grid times the sampled coefficient error vanishes.
* The time-integrated input $\Re(\overline{u_k}\cdot N_k(u))$ to $\tfrac12|u_k|^2$ has margin $3|k|R^2\sqrt T E_M$ by (1). Sum margins for finite sets. The internal mode transfers through a symmetric low-frequency ball cancel by incompressibility, so its net input measures exchange across the boundary up to sign.

The certified error of the midpoint is half the final interval length including these margins and any outward rounding. No unknown infinite-dimensional distance is needed to use a computed interval.

## 4. Sharpness of both limits

Use the countable product topology of uniform-in-time convergence in each Fourier coordinate, augmented by $r$. The coefficient bounds and Lipschitz constants put all arrays and actual paths in a common compact metric space by Arzelà–Ascoli and diagonal extraction. Each coordinate limit is a weakly continuous $L^2$ path by the common radius bound and finite-mode approximation of arbitrary $L^2$ test fields.

Consider any convergent sequence of feasible arrays with $M\to\infty$. By (3),
$$
 \int_0^T d(y)\le D+b/(2\nu).
$$
For any fixed $K$, the squared $L^2_{t,x}$ norm of the tail above $K$ is thus $O(K^{-2})$ uniformly along the sequence. Coordinate convergence and the same bound on the limit by lower semicontinuity imply strong $L^2_{t,x}$ convergence. Now (1) passes the nonlinearity in (2) for each fixed $k$. Approximate each time by grid points using the fixed-mode Lipschitz bound. We obtain all integrated mode equations. This gives the distributional, pressure-projected equation by Fourier testing.

Write $u$ for the limit. For any terminal $t$ approximate it by nodes $t_i$. Energy there is lower semicontinuous by finite partial sums. The same argument for integrated dissipation uses nonnegative finite partial sums, with converging integration endpoints. Thus (3) gives the energy inequality at zero with $r$ on the right. For (4), approximate an arbitrary interval $[a,a']\subset[0,t]$ by grid intervals. Use strong spacetime convergence on the right and finite partial sums on the left. The limiting inequality holds on every interval. By differentiation in the starting time it gives the energy inequality for almost every $s<t$ at each fixed $t$. Take a common full-measure set for countably many dense terminal times including $T$, then use weak continuity and lower semicontinuity to pass to all terminal times after each such $s$.

For optimizing measures, pass along a subsequence to a weak limit on the common compact space. It is concentrated on cluster points of admissible arrays: for each level $n$ the closure of the union of all later array sets has full measure in the limit. Hence the preceding pathwise conclusions apply. By (5) the initial law is $\mu$, because polynomials in every finite set of bounded initial coordinates determine its marginal and the coordinates determine the law. Also $r\ge e(u(0))$ almost surely by finite partial sums, and their expectations agree by (5). Thus equality holds almost surely. This recovers the actual initial energy inequality and strong initial continuity. The limiting law is admissible. This step explains why the initial mean energy datum is included.

For the passage of objectives one may couple the subsequence and limit with almost sure convergence in the compact metric space by the Skorokhod representation theorem. The pathwise argument yields strong spacetime convergence in this coupling, and bounded convergence applies because all velocities have norm at most $R$. The same products and estimates as in §3 pass the objectives, including the product of means. Alternatively one may approximate them uniformly on the sets of paths by cutting at a fixed $K$, using the uniform integrated tail above. The same compactness proof works for the true laws. Therefore no asymptotic extremum can overshoot the actual extrema. The inclusions of §3 exclude undershooting. This proves the theorem, also with shrinking moment intervals containing the true values. If nested numerical bounds are desired, intersect the successive valid intervals.

## 5. A transfer bound from Gaussian filtering

The following optional refinement uses the algebraic inequality (2) in [Titov, Problem 59, pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/d91db3965c02fb72ce1bf5163be75488591e75cc/problem-59-gaussian-stress/proof.md). It is separate from §§1–4. Let $G_\ell$ be the periodic Gaussian of standard deviation $\ell$, as a convolution density for normalized volume. Put $m_\ell=G_\ell*u$ and $C_\ell=G_\ell*(u^{\otimes2})-m_\ell^{\otimes2}$. The spatially averaged flux
$$
 F_\ell(u)=-\int C_\ell:\nabla m_\ell\,dx
$$
is a continuous homogeneous cubic of $u$ on the real solenoidal $L^2$ space at each fixed $\ell>0$. The determinant correction in the preceding proof integrates to zero: the determinant of the gradient of a smooth periodic vector field is a divergence by the cofactor identity. Apply the cited local inequality first to smooth fields, then use $L^2$ approximation at this fixed filter scale. Since $\int\operatorname{tr}C_\ell\le\|u\|_2^2$ and $\|\operatorname{tr}C_\ell\|_\infty\le\|G_\ell\|_\infty\|u\|_2^2$, we get
$$
 |F_\ell(u)|\le A_\ell\|u\|_2^3,\qquad
 A_\ell=\frac{4\sqrt{\|G_\ell\|_\infty}}{3\sqrt{3(2+\sqrt[3]{16})}\,\ell}.
$$
The symmetric trilinear polarization has the same norm bound. Here is the degree-three argument. Restrict to a finite-dimensional real subspace and denote the trilinear norm by $M_0>0$. By the spectral theorem applied in the first two slots with the third fixed, there is a maximizing triple $(x,x,z)$ of unit vectors. Among such triples maximize $|\langle x,z\rangle|$, choosing signs with the value $M_0$ and inner product $c\ge0$. Equality in Cauchy–Schwarz gives the representing vectors $B(x,x,\cdot)=M_0 z$ and $B(x,z,\cdot)=M_0 x$. If $c<1$, then $y=(x+z)/\|x+z\|$ satisfies $B(y,y,x)=M_0$ and $\langle y,x\rangle=\sqrt{(1+c)/2}>c$, a contradiction. Thus a diagonal triple realizes the norm. Apply this to the span of any three inputs.

Telescoping the cubic on the ball now gives a time-integrated margin
$$
 3 A_\ell R^2\sqrt T E_M
$$
for the ensemble-averaged flux with time weight bounded by one. On a finite array its Gaussian multipliers can be enclosed to arbitrary accuracy, for instance by rational intervals for $e^{-\ell^2|k|^2/2}$ and the Gaussian series at zero for $\|G_\ell\|_\infty$ (the one-dimensional positive tail is bounded by a geometric series after truncation). The same compactness proof establishes sharp endpoints. Only the margin uses the determinant refinement. The cruder coefficient $4/9$ follows from the uncorrected estimate in the same source.

## 6. Interpretation

The optimization is a sequence of finite closed problems with increasing input order, allowing all unresolved motions compatible with the data and the energy inequality. Whenever strong solutions exist through $T$ for almost every initial field, weak–strong uniqueness makes every target single valued. For any fixed positive tolerance, with computable inputs, one can then refine until the certified interval is short enough. More generally the same holds if that one target is uniquely determined. For a given linear statistic, this is a pointwise determination theorem for a fixed initial law. In the nonunique case the endpoints describe the intrinsic range over the specified class, without any selection rule.

The construction can be prohibitively expensive. It does not give a closed low-order evolution equation, a rate for convergence of the optimized extrema, or uniform control as $\nu\downarrow0$. The explicit projection margins alone are not the uncertainty due to all admissible paths. A stationary, externally forced or infinite-volume turbulence model may require additional assumptions. The [finite-order obstruction](statistics.md) explains why a uniform order bound on a smooth energy ball would be too much to expect under the branching hypotheses.

## 7. Certifying the entire Reynolds field

One can go beyond separately tested values. Put the Frobenius $L^1([0,T]\times\mathbb T^3)$ distance on whole stress fields, identifying functions equal almost everywhere. Let $\mathcal K$ be the true attainable set, $\mathcal K_M$ the set of polynomial stress fields of the feasible array laws. Both sets are compact. For the former use the compactness argument of §4 with exact trajectories; for the latter all field coefficients are determined by the finite feature vector of §2. Then
$$
 \sup_{S\in\mathcal K}\operatorname{dist}(S,\mathcal K_M)\le 4R\sqrt{T} E_M,\qquad
 \lim_{M\to\infty}\sup_{S\in\mathcal K_M}\operatorname{dist}(S,\mathcal K)=0.
 \tag{7}
$$
Indeed the first estimate is the pre-testing $L^1$ bound in §3. For the second, if a subsequence stayed a positive distance away, extract a limiting law as in §4. Strong spacetime convergence in the coupling and bounded convergence imply convergence of the stress in $L^1$, contradicting the separation. Thus we have Hausdorff convergence of sets of **fields**, including when the set has more than one member.

A finite stopping certificate for a single prediction is
$$
 \|S_M-S\|_{L^1}\le \operatorname{diam}(\mathcal K_M)+4R\sqrt{T} E_M
 \quad(S_M\in\mathcal K_M,\ S\in\mathcal K).
 \tag{8}
$$
If the true field is unique, this tends to zero. The diameter is an optimization over two admissible laws, with finite-dimensional reduction as in §2. For an explicit certified upper approximation, take $n=(2M+1)^3$, $L_*=\nu M^2R+MR^2$. Each polynomial velocity has supremum at most $\sqrt n R$, Lipschitz constant at most $M\sqrt n R$ in each spatial coordinate and $n L_*$ in time, by summing modes. For the norm of the difference of two stress fields, corresponding bounds on the coordinate Lipschitz constants are $8MnR^2$ in space and $8n^{3/2}RL_*$ in time, by the product rule. These bounds also hold across time nodes by continuity. On a uniform product mesh with spacings $\Delta x,\Delta t$, the quadrature error using one corner per cell is at most
$$
 8T\big(3MnR^2\Delta x+n^{3/2}RL_*\Delta t\big).
$$
With equispaced angles the trigonometric values are algebraic. Nonnegative square roots at sample points are polynomial constraints with sign conditions. One can therefore maximize this quadrature by real algebraic methods at algebraic data and add the stated error. Any relaxed input intervals are used for **both** laws, permitting different inputs within the certified boxes to give an upper estimate. For general computable inputs choose rational enclosing moment data with widths tending to zero and fixed algebraic physical parameters, or first transform all times to the unit interval for varying parameters. For implementation a polynomial with approximated coefficients may be returned with its explicit additional rounding allowance. There is no assumed known modulus of convergence of the second bound in (7).

## 8. Known external driving

The same prediction theorem, including (7)–(8), holds for a prescribed deterministic solenoidal force $f$ with finitely many spatial Fourier modes and piecewise polynomial time dependence. We detail how to change the finite inequalities. Use the forced Leray–Hopf convention with work $2\int\langle f,u\rangle$ on the right in the squared-norm inequalities. Start at a level $M$ retaining the entire force. Use certified bounds
$$
 \|u(0)\|_2\le R_0,\quad \int_0^T\|f\|_2\le F,\quad \sup_t\|f(t)\|_2\le F_\infty.
$$
Take $R=R_0+F$, $D=(R_0^2+2RF)/(2\nu)$. The energy inequality gives both bounds, using the square-root comparison argument in [the example](example.md), §2, for the velocity norm. Modify the construction as follows.

* Use $r\le R_0^2$ and retain the velocity radius $R$. Increase $L_k$ and $L_*$ by $F_\infty$, also in $\eta$. Add $f_k$ inside the integrated vector field in (2). No truncation error occurs in this term.
* In (3) add $2\int_0^{t_i}\langle f,y\rangle$ to the right and replace $b$ by $b+2F\eta$. In (4) add $2\int_a^{a'}\int_s^{t_i}\langle f,y(t)\rangle\,dt\,ds$ on the right and make the same replacement of $b$. Indeed the force is supported in the retained modes, so the work error on any interval is at most $2F\eta$.
* Equation (3) now gives a uniform integrated gradient bound $D+(b+2F\eta)/(2\nu)$ for all arrays. Strong spacetime convergence passes the work terms. All estimates (6)–(8) use the new $R,D,\eta$. The nonlinear transfer remains the same functional, with direct work accounted for separately in the shell balance.

Thus the sufficient data and procedure cover a standard form of large-scale driving. The input law remains prescribed. The construction does not select an unknown invariant measure.

## 9. Beyond a common energy radius

For the unforced case the full-field argument also works for a fixed initial law with finite second moment $H=\int\|a\|_2^2d\mu(a)$, given effective access to its truncations and tail. For a radius $R$ replace every datum of norm greater than $R$ by zero. Supply (5) for this truncated law and an upper bound $d_R\ge\int_{\|a\|>R}\|a\|^2\,d\mu$ tending to zero. These are extra inputs, not recovered for free from a fixed low-order moment list.

In any admissible law replace the tail trajectories by the zero path. Conversely any law for the truncated problem can be lifted to the original by removing a mass $\mu(\|a\|>R)$ of zero paths and adding the restriction of one reference admissible law to the tail. There is enough zero mass since the energy inequality makes every zero-start trajectory zero. Coupling in either direction gives mean square trajectory discrepancy integrated in time at most $T d_R$. The second moment changes by at most $T d_R$ in $L^1$, while the product of the two means changes by at most $2T\sqrt{H d_R}$. Consequently the Hausdorff distance of true stress sets is bounded by
$$
 T(d_R+2\sqrt{H d_R}).
$$
Add this to (8) for the truncated calculation. If the original field is unique, the diameters of the true truncated sets tend to zero by this bound. Dovetailing increasing radii and levels eventually yields a certificate below any fixed tolerance in that case. This last extension concerns the second-order field, without assuming third moments.
