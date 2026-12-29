# A downstream exclusion when the two routing levels agree to leading order

Partial result for PC-727, conditional on the approximation and on the single-profile hypotheses of [the routing proof](routing.md). Write $s_k$ for the escaping length, $\epsilon_k=\nu/s_k$ and $a_k,b_k$ for the two connectivity thresholds of §2 there. The obstacle stays a positive distance upstream of the entire pair in the scaled limit.

**Statement.** Suppose the limiting profile is an axially displaced, scaled copy of an impulse-maximizing Sadovskii patch pair of [Choi, Jeong and Sim, Theorem 1.2](https://arxiv.org/pdf/2406.11379), in its stationary frame with the exterior flow directed to the right. Then
$$
 \liminf_k \frac{|a_k-b_k|}{\sqrt{\epsilon_k}}>0 .
\tag{10}
$$
In particular no such single downstream profile is possible for reflection-symmetric approximants. The limiting symmetry alone is insufficient to infer symmetry of the approximants. The argument gives a necessary nonzero separation on the wake scale, without assuming a rate of convergence of the velocities.

## 1. Geometry of the variational patch

Use coordinates of the centered, unit-impulse upper patch $\Omega$ of area $A_p$, height coordinate $y>0$ and speed $W>0$. The lab stream $\psi_{\rm lab}$ is positive in the upper half-plane. The stationary stream with positive exterior velocity is $W y-\psi_{\rm lab}$. The set $\Omega=\{\psi_{\rm lab}>Wy\}$ in the upper half-plane has curl $-1$ for this stationary flow. Write $D$ for its positive axial endpoint and write $U(X)=\partial_y\psi_{\rm lab}(X,0)$ for $X>D$.

We use the following precise results of [Huang and Tong, A New Variational Approach to the Sadovskii Vortices](https://arxiv.org/pdf/2612.16441), at their exponent $q=1$. This exponent is unrelated to the damping ratio in (1).

* By their Theorems 1.1, 1.5 and 1.6, maximizing kinetic energy at unit impulse and vorticity bounded by one has an optimizer given by a bounded open patch after normalization. Indeed from a minimizer take the indicator in Theorem 1.6(2) and dilate to unit impulse, preserving the quotient (1.17). Thus maximization over the class of bounded open unit-impulse patches in Choi, Jeong and Sim attains the same maximum, since the two kinetic energies differ by a constant normalization from reflection. Every maximizer being used here therefore satisfies Theorem 1.6(3).
* In the normalization of that theorem $\phi=\psi_{\rm lab}/W$. In fact $W=4K/(3\mu)$ with $K$ the half-plane energy of (1.15) and $\mu=1$ the impulse. By Theorems 1.3 and 1.5 the boundary in $y>0$ is a regular analytic cap, a strictly decreasing graph on the right, meeting the axis perpendicularly at the two endpoints. The inverse graph has derivative tending to zero there. The only off-axis zeros of $Wy-\psi_{\rm lab}$ in the upper half-plane form the cap by the strict monotonicity of $\phi/y$ in $y$. Along the axis inside the patch interval the velocity points strictly to the left by Hopf's lemma on the positive function $\psi_{\rm lab}-Wy$ with Laplacian $-1$ in the patch. Outside it the velocity is strictly to the right by the exterior harmonic problem. The arcs in §1 of the routing proof are therefore regular away from the vertices. Near a vertex the inverse graph $x=l(y)$ has $l'(y)\to0$ and $l(y)-D=o(y)$ on the right. It crosses small concentric circles transversally exactly once, and likewise at the other endpoint and on reflection.
* By their Theorem 1.2 the lift
$$
 F(x,u,v,w)=\phi(x,\rho)/\rho,\qquad \rho=\sqrt{u^2+v^2+w^2},
$$
minimizes, on the full admissible four-dimensional class, the quotient of $\frac12\int|\nabla F|^2$ by $(\int (F-1)_+/\rho)^{2/3}$. Crucially competitors need not be rotationally invariant in the last three variables.

Here is the additional angular comparison we need. In the $(x,u)$ plane reflect about a line at angle $\gamma\in(0,\pi/2)$ from the positive $x$ axis, fixing $v,w$. Call this reflection $\sigma$. On the double sector where $|x|>|(\sigma z)_1|$, put the larger of $F(z),F(\sigma z)$, and on its complement the smaller. This operation preserves the Dirichlet integral. To check gluing on the two sector boundaries, on the reflecting line the values coincide, and on the perpendicular line the reflection flips both $x,u$ while preserving $v,w$. There too the values coincide by the evenness in $x$ and the radial symmetry in $(u,v,w)$. This gives matching Sobolev traces and the two min/max gradients just permute under reflection on the paired sectors. The $L^4$ norm is unchanged, and the weighted integral is finite since the superlevel set has bounded support and $1/\rho$ is locally integrable in four dimensions.


On the chosen sector $1/\rho$ is strictly larger than its reflected value. The denominator would strictly increase for any strict reversal of the ordering of $(F-1)_+$ on a set of positive measure. Hence no reversal occurs. For a fixed reflection this holds pointwise wherever the two transverse radii are positive, by continuity there. Apply it with $v=w=0$ and $\gamma$ the bisector of any two distinct directions in the first quadrant. On each circle centered at the origin the patch then occupies an initial angular interval measured from the horizontal axis in that quadrant. Since the cap is a decreasing graph, the closed body $K_p=\overline{\Omega\cup\Omega_-}$ is star-shaped with a continuous radial function. The boundary radius is nonincreasing in the polar angle from $0$ to $\pi/2$. The two-sector argument is included here because monotonicity of the Cartesian graph alone would not give this conclusion.

## 2. Bound on the exterior conformal map

Let $g$ map $|w|>1$ conformally onto the exterior of $K_p$, fixing infinity with real positive leading coefficient $c$. By symmetry it is real on the real axis and odd. It extends homeomorphically to the boundary by the Jordan-domain correspondence. The point $1$ maps to $D$ and $i$ to the top of the pair. Define
$$
 k(w)=\log\frac{g(w)}{cw},\qquad k(\infty)=0.
$$
The analytic logarithm exists by inversion at infinity, since the ratio has no zeros including at infinity. Its real boundary part has zero mean, is even and $\pi$-periodic, and is nonincreasing for angles $0\le\theta\le\pi/2$. This last assertion uses the order of points on the star-shaped boundary from §1.

We claim on the real ray $r>1$,
$$
 k(r)\ge0,\qquad -r k'(r)\ge k(r),\qquad 0<g'(r)\le c .
\tag{11}
$$
Indeed the real boundary part is a positive Stieltjes mixture of the indicators of $\{|\theta|<\eta\bmod\pi\}$, $0<\eta<\pi/2$, each centered by subtracting its angular mean. This follows by writing a decreasing function as a constant plus the integral against its negative differential. On the real ray the exterior Poisson extension of each centered step is
$$
 \frac2\pi\sum_{n\ge1}\frac{\sin(2n\eta)}n r^{-2n}
 =\frac2\pi\arctan\frac{\sin(2\eta)}{r^2-\cos(2\eta)}.
$$
Put $s=\sin(2\eta)$ and $d=\cos(2\eta)$. For the arctangent alone, its negative derivative with respect to $\log r$ is
$$
 \frac{2r^2s}{r^4-2r^2d+1}\ge\frac{s}{r^2-d}\ge\arctan\frac{s}{r^2-d},
$$
where the first comparison reduces to $r^4\ge1$. Integration gives the first two claims since $k$ is real on the ray. Then $g'/c=e^k(1+rk')\le e^k(1-k)\le1$. Positivity follows from conformality and the normalization at infinity.

## 3. Two actions and one velocity

Let $X=g(r)>D$ denote the absolute distance of the body from the pair center before rescaling. The upstream point is $-X$. Symmetry allows evaluation on the right. Put $V_*(X)=W-U(X)$, the stationary axial speed there. The positivity of $U$ follows from
$$
 U(X)=\frac1\pi\int_\Omega \frac{y}{(X-x)^2+y^2}\,dx\,dy.
$$
The exterior stream pulled back by $g$ is the imaginary part of $Wc(w+w^{-1})$. Indeed both vanish on the circle and their difference is harmonic tending to zero at infinity, by oddness of $g$ and decay of the laboratory stream. Therefore
$$
 V_*(X)=\frac{Wc(1-r^{-2})}{g'(r)},\qquad
 \frac{V_*(X)}{U(X)}\ge r^2-1 .
\tag{12}
$$
The second inequality follows from (11) and $0<V_*<W$.

In the scaled coordinates let $m>0$ multiply velocities and $l>0$ multiply distances relative to the unit-impulse patch. The curl magnitude is $m_0=m/l$ and $M=m^2 A_p$. By the real part of the same complex potential,
$$
 T=mlWc(r+1/r-2),\qquad S=4mlWc,\qquad
 z=\sqrt{S/T}=\frac{2\sqrt r}{r-1}.
\tag{13}
$$
Indeed $T$ is the integral of the speed along the incident axis from the body to the near endpoint. $S$ is the integral along just one exterior arc from the near endpoint to the far one. On that arc the potential increases from $-2Wc$ to $2Wc$ in the undilated coordinates. One may first integrate on compact subarcs, where the boundary is analytic, and then pass to the endpoints by continuity and finite arc length.


## 4. Incompatibility

Suppose (10) fails. Along a subsequence the difference divided by $\sqrt{\epsilon_k}$ tends to zero. By §§5–6 of [the routing proof](routing.md) both scaled thresholds then converge to zero. Its (9) implies
$$
 M\ge \frac{\mathcal E}{2\pi}(z-\arctan z).
$$
On the other hand [the power inequality (22)](../advance/amplitude.md) gives $\mathcal E\ge 2M V_*(X)/U(X)$. It uses the physical core and the two lobes on disjoint scales and does not assume energy equality for the escaping profile. Thus (12)–(13) imply
$$
 1\ \ge\ \frac{V_*(X)}{\pi U(X)}(z-\arctan z)
 \ \ge\ \frac{r^2-1}{\pi}(z-\arctan z)\ >\ \frac4\pi .
\tag{14}
$$
For the strict inequality put $D_*(r)=(r^2-1)(z-\arctan z)$. Then $D_*(1+)=4$, and
$$
 D_*'(r)=2r\{z(1-1/r)-\arctan z\}
 =4r\{r^{-1/2}-\arctan(r^{-1/2})\}>0 .
$$
Here $\arctan z=2\arctan(1/\sqrt r)$ for $r>1$. The contradiction proves (10).

**Scope.** This rules out the described single variational pair with a common routing level to leading order, for every strictly positive gap. It does not prove that all inviscid patch pairs are variational. It does not remove unequal routing levels, different profile topologies, touching the collapsed solid, nonzero damping on the profile scale or multiple nonconstant scales. No conclusion of existence for every obstacle and every prescribed speed follows.


## 5. An observable consequence on the axis

Let $x_F,x_R$ be the horizontal coordinates of the two vertices. There are points $x_{F,k}\to x_F$ and $x_{R,k}\to x_R$ on the axis such that
$$
 c_1\sqrt{\epsilon_k}\ \le\
 \left|\int_{x_{F,k}}^{x_{R,k}} v_{k,2}(x,0)\,dx\right|
 \ \le\ c_2\sqrt{\epsilon_k}
\tag{15}
$$
for all sufficiently large $k$, with constants for the sequence, $0<c_1\le c_2<\infty$.

Indeed in a fixed small front disk the two positive marks are on opposite sides of the axis, and so are the two negative marks. For regular $t$ just below $a_k$, a positive connection must cross the diameter where $y=0$, giving $\max_{\rm diameter}\psi_k\ge a_k$ on taking a limit. For regular $t$ just above $a_k$, the negative connection gives $\min_{\rm diameter}\psi_k\le a_k$. Thus some point of the diameter attains $a_k$. The rear disk gives the same fact for $b_k$. Use §2 of the routing proof and a diagonal sequence of disks shrinking sufficiently slowly. This yields both points, with no assumption that either one is a critical point. Since $\partial_x\psi_k=-v_{k,2}$, the signed integral is exactly $a_k-b_k$. The lower bound follows from (10) and the upper bound from §6 of that proof.

In particular it would suffice to bound the absolute value of the signed integral by $o(\sqrt{\epsilon_k})$ uniformly over endpoints approaching the two vertices. One stronger sufficient bound would be an $o(\sqrt{\epsilon_k})$ bound for the integral of $|v_{k,2}|$ over a fixed slightly enlarged segment. The statement does not assert (15) at fixed, unadjusted endpoints.


A second expression isolates the asymmetry this test would need to control. For axis points $P=(x_{F,k},0)$ and $Q=(x_{R,k},0)$ put
$$
 K_{P,Q}(z)=\frac1{2\pi}\log\frac{|z-Q|}{|z-P|},\qquad
 e_k(x,y)=\tfrac12(\omega_k(x,y)+\omega_k(x,-y)).
$$
With a smooth radial cutoff $\chi_L$ equal to one on $B_L$ and zero outside $B_{2L}$ one has
$$
 a_k-b_k=\lim_{L\to\infty}\int \chi_L K_{P,Q}\,e_k\,dz .
\tag{16}
$$
Indeed extend the velocity by zero into the solid. The stream has no jump of its gradient at a no-slip wall. For $f=\psi_k-B y$ with $B$ the far speed, $-\Delta f=\omega_k$ distributionally, and $\nabla f\in L^2$ for each fixed $k$. Now $-\Delta K_{P,Q}=\delta_P-\delta_Q$. Test the equation for $f$ by the cut-off kernel, smoothing the logarithms first and then passing to the limit by local smoothness at $P,Q$. The error in $-\Delta(\chi_L K_{P,Q})$ off the two poles has integral zero, size $O(L^{-3})$ and support in a ring of radii $L,2L$. Subtract the ring mean of $f$ and use Poincaré. Its pairing costs at most $C L^{-1}\|\nabla f\|_{L^2({\rm ring})}$, which tends to zero at fixed $k$. Evenness of the kernel allows the replacement by $e_k$. No exchange of the limits in $L$ and $k$ has been used.

The very small core cannot supply the required order directly. For radii $\rho\to0$ about the origin, the kernel is bounded uniformly there. On rings of radius $r$ with $1/s_k\le r\le\rho$ the incoming wake estimate (5) and Cauchy–Schwarz give
$$
 \int_{r<|z|<2r}|\omega_k|\,dz\le C\epsilon_k^{1/4}r^{3/4}.
$$
The remaining core costs $O(1/s_k)$ by the global enstrophy bound. Thus the region of radius $\rho=o(\epsilon_k^{1/3})$ contributes $o(\sqrt{\epsilon_k})$ to (16). Near the two poles the uniform local curl bound gives a cost $O(\rho^2(1+|\log\rho|))$ for the union of disks of radius $\rho$. For example radii $\rho=\epsilon_k^{1/3}$ at these poles suffice. These estimates leave the integral over the rest of the plane uncontrolled at the required order. In particular an odd **limiting** curl only gives qualitative cancellations on fixed compact sets.

