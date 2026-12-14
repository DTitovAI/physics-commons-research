# Ancient Coulomb dynamics from one finite-mass slice

This is the finite-mass part of [the proposed full argument](rigidity.md). It can also be read separately. Section 8 is supplementary.

## 1. Statement

Write $r=|z|$, $\Pi_z=I-z\otimes z/r^2$ and
$$
 K(z)=\Pi_z/(8\pi r),\quad b(z)=\operatorname{div}K(z)=-z/(4\pi r^3),
 \qquad \operatorname{div}b=-\delta_0 .
$$
Convolutions act in $\mathbb R^3$. Consider a smooth classical solution on $(-\infty,0]$ of
$$
 \partial_t f=\nabla\cdot((K*f)\nabla f-f(b*f)),\qquad
 0\le f\le1,\quad W(t)=\int f(t,v)\langle v\rangle^{-1}dv<\infty
$$
at every time, as in Silvestre's Conjecture 7.5 [S]. The normalization agrees with PC-669.

**Theorem.** If $0<\int f(t_*,v)dv<\infty$ at even one time, then $f$ is a stationary Maxwellian. No moment of positive order, finite entropy, tightness in time, or decay of derivatives at infinity is assumed. In particular this rules out infinite-energy ancient solutions with positive finite mass. The [power growth theorem](power.md) weakens the condition to an upper bound by a universal positive power on accumulated mass at one slice, permitting divergent mass at the outset. The [logarithmic growth proof](growth.md) gives a separate argument under a stronger hypothesis. Section 8 gives a second rigidity result for stationary and recurrent states under a bounded weighted mass condition, allowing infinite mass a priori.

**Idea.** A small angular collision cost for a gas with two separated groups forces dispersion in at least two directions. A third, transversely separated centre then forces dispersion in the remaining direction. Entropy limits this on suitably long time windows. A localized test against particles near the resulting concentration centre bounds the time spent by particles in distant velocity shells. Once the first moment has been recovered, the sign of the bulk drift in an outward tail test gives a moment of order strictly greater than two.

All constants may depend on the mass and on fixed cutoffs. Write $f_*=f(t,w)$, $z=v-w$. Integrals without limits in velocity are over all space. $C$ can increase between estimates.

## 2. Reduction to fixed mass

On a compact subinterval where no slice is identically zero, $W$ is bounded. Indeed, if $t_j\to s$ with $W(t_j)\to\infty$, divide the nondivergence equation $f_t=(K*f):D^2 f+f^2$ by $W(t_j)$. On bounded sets the normalized convolution tends along a subsequence to a constant positive semidefinite matrix $B$ with trace $1/(4\pi)$. The contribution from each fixed ball tends to zero by $f\le1$. Beyond radius $A$ the change of kernel under a bounded displacement is at most $C/A$ times the weight, and the trace differs from the normalized weight by a vanishing relative error. Take the limit at the origin first, then let $A$ increase. Smoothness now gives $B:D^2 f(s)=0$. The bounded harmonic function theorem on affine translates of the range of $B$ implies constancy along those translates. Even one invariant coordinate is incompatible with $W(s)<\infty$ for a nonzero continuous nonnegative function.

For smooth compact tests the weak equation is
$$
 \frac{d}{dt}\int f\phi
 =\iint ff_*\{K(z):D^2\phi(v)+b(z)\cdot(\nabla\phi(v)-\nabla\phi(w))\}. \tag{1}
$$
This follows by integration by parts and exchange of the pair. For $\phi(v)=\chi(v/R)$ with a smooth unit-ball cutoff supported on the ball of radius two, the right side is bounded by
$C R^{-2}\int_{B_{2R}} f(v)\int f(w)/|z|\,dw\,dv$. The mass in $B_{4R}$ is $O(R)$ on the compact time interval. Splitting the inner integral at distance $(\int_{B_{4R}}f)^{1/3}$ for the near population bounds it by $C(R^{2/3}+1)$ including the exterior. Thus the time derivative is $O(R^{-1/3})$. Integrating (1) and increasing $R$ preserves the mass $M$ on the whole nonzero time component containing $t_*$. There it is now finite, so the derivative bound improves to $C_M R^{-2}$. No finite endpoint of that component can be a zero slice, by taking $R$ large and passing to the endpoint in this last cutoff estimate. This proves the reduction. We will use repeatedly
$$
 \sup_v\int g(w)/|v-w|\,dw\le C\|g\|_\infty^{1/3}\|g\|_1^{2/3}. \tag{2}
$$

## 3. An entropy balance that does not require entropy

For $0<\delta<1/2$ set
$$
 B_\delta(s)=\int_0^s\log\frac{1+\delta}{x+\delta}\,dx,\quad
 e=\nabla\log(f+\delta),\quad h=f-\delta\log(1+f/\delta),\quad
 E=\delta\log(1+1/\delta).
$$
Then $\nabla h=fe$, $0\le f-h\le\min(f,E)$. Denote by $D_\delta$ the half integral of $ff_* (e-e_*)\cdot K(z)(e-e_*)$. On $[a,b_0]$,
$$
 \int B_\delta(f(a))+\int_a^{b_0}D_\delta(t)\,dt
 \ \le\ \int B_\delta(f(b_0)) + M E(b_0-a). \tag{3}
$$
Indeed the time derivative of the entropy on the right equals
$\int(f+\delta)e\cdot(K*f)e-\int hf$. The cross term in the square for $D_\delta$ is $\iint \nabla h(v)\cdot K(z)\nabla h(w)=\int h^2$. Thus the error is at most $\int h(f-h)\le ME$.

Here and below this argument can be made with spatial cutoffs first. Test with $\chi(v/N)B_\delta'(f)$ and integrate the terms containing the cutoff gradient once more by parts, using $\nabla B_\delta(f)$ and $\nabla h$. The boundary errors are bounded by $C_{\delta,M}(N^{-1}+N^{-2})$ per unit time since $K*f,b*f$ are bounded by splitting at radius one, and $|B_\delta(f)|+|fB_\delta'(f)|+h\le C_\delta f$. This gives spacetime integrability of the nonnegative diagonal term. The cross term with two cutoffs passes by Cauchy–Schwarz and the diagonal bound. Integrating it by parts in both variables gives the diagonal delta mass and errors bounded by $C_M(N^{-1}+N^{-2})$ as $h\le f$. These computations use the distributional divergence identities for $K,b$ and need no boundary decay of derivatives.

For a smooth test with $\|\nabla^j\phi\|_\infty\le C R^{-j}$ for $j=1,2$, the weak derivative can also be written
$$
 -\tfrac12\iint ff_*(\nabla\phi(v)-\nabla\phi(w))\cdot K(z)(e-e_*)+\mathcal E,\qquad
 |\mathcal E|\le C_M R^{-2}E^{1/3}. \tag{4}
$$
Replace $\nabla h$ by $\nabla f$ and integrate the difference by parts. The derivative of the kernel costs $O(|z|^{-2})$ but the gradient difference supplies a factor $|z|$. Apply (2) to $f-h$. The squared test factor in Cauchy–Schwarz is bounded by $C\min(|z|/R^4,1/(R^2|z|))\le C/R^3$. Thus on a time window of length $T$ with integrated cost at most $Q$, the variation between any two times at distance $\tau$ is bounded by
$$
 C_M\{\sqrt{\tau Q/R^3}+\tau R^{-2} E^{1/3}\}. \tag{5}
$$
Constants, or tests constant outside a ball, are permitted by mass conservation.
## 4. Concentration on a past window

Use $[-T,0]$, $T\ge2$, $\delta=T^{-30}$. Two versions of the argument will be needed.

* Initially $Q=C_M(1+\log T)$ is an upper bound in (3). In fact $\int B_\delta(f(0))=o(\log T)$ by dominated convergence after division by $\log T$, since $B_\delta(s)\le s\log((1+\delta)/\delta)$. For each fixed $\beta\in(0,1)$, uniformly on the window, the mass where $f<T^{-\beta}$ tends to zero. Use $B_\delta(f)\ge f\log((1+\delta)/(T^{-\beta}+\delta))$ there.
* Once the second moment is finite and conserved, (3) gives the same bound $C_M(1+\log T)$ on a window ending at **any** past time. Then the concentration claim below holds directly by Chebyshev's inequality.

Fix $\eta=10^{-7}$. We claim that at every time in this window some ball of radius $L=T^{1/500}$ contains at least $(1-\eta)M$ for all sufficiently large $T$. In the second version a fixed $L\ge1$ works for all past time.

Fix a time on the window and suppose every ball of the specified radius $L$ captures less than $(1-\eta)M$. Let $s$ be the smallest radius of a ball $B_s$ containing $M/2$ at that time. This minimum exists by boundedness, integrability and continuity in the radius. Set $d_0=\max(L,s/2)$. For each $v\in B_s$, at least $\eta M$ lies at distance greater than $d_0$ from $v$, by the supposition if $d_0=L$ and by minimality otherwise. By (5) with a cutoff about the origin, one can place all but $\eta M/8$ in a ball of radius $C(TQ)^{1/3}$, increasing $C$ and using the fixed terminal mass. Therefore on some dyadic band $r_0\le |v-w|\le2r_0$, $r_0=2^jd_0\le2C(TQ)^{1/3}$, the pair mass **with $v\in B_s$** is at least $c_\eta M^2/(1+j)^2$, by summability. There are two balls of radius $r_0/100$, the first meeting $B_s$, at distance comparable to $r_0$, each with mass at least $m=c_M/(1+j)^2$ (decrease the constant as needed). Indeed partition into cubes of side $r_0/100$ and join cubes meeting the pair relation. The degree is bounded by a numerical constant $N$. If each edge has an endpoint of mass below $m$, the sum of ordered edge products is at most $2NmM$.

Use cutoffs in twice those balls. By (5) each enlarged ball retains at least $m/2$ on an adjacent interval of length $c m^2 r_0^3/Q$ inside the window, choosing either time direction. This length is at most $T/2$ by the upper bound for $r_0$ and choice of $c$. The error with $E^{1/3}$ is negligible uniformly. At some time on this interval $r_0^3D_\delta\le C Q^2/m^2$.

Work at this selected time, translating the first centre to the origin. For a smooth nonnegative weight $\psi$ supported on $B_{8r_0}$ with $\|\psi\|_\infty+r_0\|\nabla\psi\|_\infty\le C$, let $m_\psi=\int\psi f$ and $y_\psi=m_\psi^{-1}\int w\psi(w)f(w)\,dw$. On $U=B_{8r_0}$ we have
$$
 m_\psi\int_U |(v-y_\psi)\times\nabla h(v)|\,dv
 \le C_M(1+\sqrt{r_0^3 D_\delta}). \tag{6}
$$
Indeed integrate $(v-w)\times(e-e_*)ff_*\psi(w)$ in $w$, then take the $L^1$ norm in $v$. Cauchy–Schwarz gives the square-root term. The piece with $\nabla h(w)$ integrates onto $\psi$, since the rotation fields are divergence free.

Use one cutoff at each enlarged ball with support in the ball of radius $r_0/20$. Their barycentres $y_1,y_2$ are separated by at least $r_0/2$. Choose a unit vector $a$ perpendicular to $y_1-y_2$. Subtracting (6) at the two centres (by the triangle inequality on the corresponding vector fields) bounds $\int_U |a\cdot\nabla h|\le P/r_0$. In what follows $P$ denotes a positive polynomial in $1+Q$ and $1+j$, allowed to increase a fixed number of times. Along lines parallel to $a$ use the one-dimensional fundamental theorem on $h$ times the first cutoff. The integral in a strip $|a\cdot(v-y_1)|<d r_0$ is at most $C dP$. Meanwhile $\int\psi_1 h\ge m/3$ since $E r_0^3=o(m)$. Taking $d=c m/P$ gives
$$
 \int\psi_1 f\,|a\cdot(v-y_1)|^2\ge c m d^2 r_0^2 .
$$
So the weight $\psi_3=\psi_1(1+a\cdot(w-y_1)/(2r_0))$ gives a third barycentre whose distance from the first line is at least $r_0/P$ by the preceding variance bound. The mass of this weight is unchanged. A second subtraction in (6) gives $\int_U|\nabla h|\le P/r_0$ by resolving a vector along two nonparallel cross products. In particular $\|\chi h\|_{3/2}\le C P/r_0$ for a smooth cutoff supported in $U$ and equal to one on $B_{6r_0}$, by the three-dimensional $W^{1,1}$ Sobolev inequality.

In these coordinates the original $B_s$ lies in $B_{5r_0}$ since $s\le2r_0$ and the first small ball meets it. By (5) on the same short interval with another cutoff, at least $M/3$ is in $B_{6r_0}$ at the selected time. On the subset with $f\ge T^{-1/500}$ we have $h\ge f/2$ for large $T$, and this subset carries at least $M/4$ there by the first entropy bound. Hence $\|\chi h\|_{3/2}\ge c_M T^{-1/1500}$. But $P/r_0\le C(1+\log T)^k T^{-1/500}$ for a fixed $k$. This is a contradiction for large $T$ and proves the claim, without a quantitative rate for the initial low-density mass.

## 5. Time spent at large velocities

From now on take $T=R^5$, $L=R^{1/100}$, $Q=C_M(1+\log T)$, and let $R$ be sufficiently large. We first work on $[-T,0]$. Suppose on a subinterval $J$ the core balls $B(X(t),L)$ from Section 4 can be chosen with $|X(t)|\le r/4$ for a given large $r\gg L$. Write
$$
 S_r(t)=\int_{|w|\ge r} f(w)/|w|\,dw.
$$
The key one-time estimate is
$$
 S_{2r}\le C_M L^2 D_\delta + C_M (L/r) S_r. \tag{7}
$$
For its proof freeze the time and write $\xi=v-X$. Use a cutoff $0\le\chi\le1$ equal to one for $|\xi|\le L$ and zero for $|\xi|\ge2L$ with $|\nabla\chi|\le 2/L$. Use also $0\le\zeta(w)\le1$ zero for $|w|\le r$ and one for $|w|\ge 2r$ with $|\nabla\zeta|\le 2/r$. Put $S_\zeta=\int\zeta f_*/|w|$. Consider
$$
 I=\iint \chi\zeta\,\xi\cdot K(z)(f_*\nabla h-f\nabla h_*).
$$
Here $|z|$ lies between $|w|/2$ and $3|w|/2$. The square bound gives $|I|\le C_M L\sqrt{D_\delta S_\zeta}$. Integrate by parts in the two variables. The main term of $-I$ is $\iint h f_*\chi\zeta\,\operatorname{tr}K$. Since $\int_{B(X,L)}h\ge(1-\eta)M-CEL^3$, this term is at least $M S_\zeta/(8\pi)$ for large $R$. The error with $\nabla\chi$ is at most $8\eta M S_\zeta/(8\pi)$ by its support and $\|K\|_{\rm op}=1/(8\pi|z|)$. All derivatives of the kernel and of $\zeta$ contribute at most $C_M (L/r)S_r$ using $h\le f$. A further cutoff at infinity can be removed by integrability. Absorb the square root with Young's inequality against the positive coefficient of $S_\zeta$, then use $S_{2r}\le S_\zeta$. This proves (7), without differentiating the choice of centre.

Whenever $|X(t)|\le r/2^{10}$ on $J$, iterating (7) six times and using $S_{r/64}\le64 M/r$ gives
$$
 \int_J S_r\,dt\le C_M L^2 Q+C_M (L/r)^6 T/r\le C_M' L^2 Q \quad (r\ge cR) . \tag{8}
$$
Here and below the constants can depend on a fixed positive $c$. The last inequality holds for sufficiently large $R$.

### Controlling the position of the core

This step avoids an implicit assumption of finite momentum. Set $A=1$, and $\phi(v)=(v/(AR))\chi_0(v/(AR))$ with a smooth unit-ball cutoff $0\le\chi_0\le1$ supported in the double ball. Define $F(t)=M^{-1}\int f\phi$. The terminal $F(0)$ tends to zero by dominated convergence. To avoid a jump of the core across the support of $\phi$, also use $G=M^{-1}\int f\chi_0(2v/(AR))$. Start on the terminal component where $G\ge0.9$ and $|F|\le 10^{-5}$. The mass condition gives $|X|\le AR+L$, hence the cutoff in $\phi$ differs from one on the core by at most $O(L/(AR))$. Consequently $|X|/(AR)\le10^{-5}+4\eta+O(L/(AR))<2\cdot10^{-5}$.

For $F,G$ the pair test in (4) vanishes when both velocities lie inside $B_{R/2}$. If $|w|$ is the larger radius and exceeds $R/2$, its squared kernel factor is bounded by $C/(R^2 |w|)$. This follows from the uniform $C/R^3$ estimate for $|w|\le 4R$ and separation when $|w|>4R$, as either both gradients vanish or $|v|\le2R$. Thus on this whole component (4) and (8) give
$$
 |F(t)-F(0)|+|G(t)-G(0)|\le C_M LQ/R+C_M T R^{-2}E^{1/3}=o(1). \tag{9}
$$
Since $G(0)\to1$, both inequalities defining the component are strict, and continuity extends it to the whole window. In particular (8) holds for every $r\ge R/16$ throughout the window, since $2\cdot 10^{-5}<1/(16\cdot 2^{10})$. The estimates use the core only at a single time in (7).

## 6. Crossing the second-moment threshold

Throughout this section $R$ is the window parameter, and $r$ a shell radius on the very same window. Constants below are independent of $r,R$. For $R/8\le r\le 4R^2$, test a smooth function between zero and one equal to one on $[r,2r]$ in radius and supported in $[r/2,4r]$. Denote its integral against $f$ by $P_r$. From (8) the time integral of the mass on its support is at most $C r L^2 Q$. From (4) its variation is at most $C L Q/r+C T r^{-2} E^{1/3}$, exactly as for (9), since one of the velocities must meet the support. Its minimum is at most its time average. Thus
$$
 \sup_{[-T,0]} P_r\le C\{r L^2 Q/T+LQ/r+T r^{-2}E^{1/3}\}.
$$
These estimates apply to any fixed enlargement of the upper bound $4R^2$. Summing geometric shells gives, for the mass between $R/8$ and $8R^2$, a bound $C R^{-0.98}$ on the whole window. There is as yet **no** bound of this order on the mass beyond $8R^2$. We next explain how to account for it.

For $|v|$ in the shell test support, in the symmetric expression (1) one can choose the variable in the support for the nonzero gradient or Hessian. The absolute kernel is bounded by $C/(r^2|z|)$. Pairs with $|z|\ge r/8$ therefore cost at most $C/r^3$. For closer pairs only mass in $[3r/8,5r]$ is needed in (2). For $R/2\le r\le R^2$ this mass is bounded by the preceding shell sum. Integrating (1) and using the same time-average bound yields
$$
 \sup P_r\le C L^2 Q \left(r/T + r^{-2}+R^{-2(0.98)/3}/r\right).
$$
Summing from $R/2$ to $R^2$ gives mass at most $C R^{-1.62}$ in $[R/2,2R^2]$, since $1+2(0.98)/3-0.02>1.62$. This estimate suffices for close pairs. For distant pairs, mere finiteness of the mass does not immediately settle the signed term below, since a large remote mass could affect the comparison. It is useful to repeat the first two shell estimates on **each larger window**. At any $t\in[-R^5,0]$ and $S\ge R$ we have $t\in[-S^5,0]$. All constants and size thresholds above are independent of the window parameter. Summing the resulting bounds over doubling $S$ proves
$$
 \sup_{[-R^5,0]}\int_{|v|\ge R/2} f\le C R^{-1.62}. \tag{10}
$$
The same argument gives $\int_{|v|\ge u} f(t)\le C u^{-1.62}$ for $u\ge R/2$ on that window. For the bulk drift we also need a bound for the first moment **inside** $R/2$. For this last step shorten the time interval.

Use $J=[-R^{9/2},0]$. Applying (10) with $S=R^{9/10}$ on $J$ gives $\int_{|w|<R/2}|w|f(w)\,dw\le C R^{9/10}$, by splitting at $R^{9/10}$. Take a radial cutoff $\psi_R(v)=q(|v|/R)$, with $q$ smooth and increasing from zero to one on $[1,2]$, constant outside. Its average integral against $f$ on $J$ is at most
$$
 C R^2 L^2 Q/R^{9/2}+ C(R^2)^{-1.62},
$$
by (8) for $r=R$ and (10) beyond $R^2$. Bound only the **increase** of this integral. For $R\le|v|\le2R$ and $|w|<R/2$, the kernel after including the swapped drift is
$$
 K(v-w):D^2\psi_R(v)+2b(v-w)\cdot\nabla\psi_R(v).
$$
At $w=0$ it equals $-2\,\partial_{|v|}\psi_R/(8\pi |v|^2)\le0$. Its difference from this value is at most $C|w|/R^4$ by differentiation. Thus the positive contribution per unit shell mass is bounded by $C R^{-3-0.10}$. For pairs with both radii at least $R/2$, (1), (2) and (10) bound the absolute contribution per unit shell mass by $C R^{-2-2(1.62)/3}=C R^{-3-0.08}$. The integrated shell mass is at most $C R L^2 Q$ by (8). Starting at a time no worse than the average therefore gives
$$
 \int_{|v|>2R} f(0)\,dv \le C R^{-2.05}. \tag{11}
$$
The slack absorbs the logarithm in $Q$. This proves finite energy at time zero.

For $\phi_N(v)=|v|^2\chi_0(v/N)$ the integrand kernel of (1) is bounded in absolute value by $C/|z|$, uniformly because the Hessian is bounded. It tends to zero by $\operatorname{tr}K(z)+b(z)\cdot z=0$. By (2), integration on any compact time interval and dominated convergence show that the truncated energies at its ends differ by $o(1)$. Use radial nonincreasing cutoffs. The energy is finite and constant throughout the past by (11). The identical argument with truncated coordinate functions gives momentum conservation.

Chebyshev's inequality now provides a fixed ball **about zero** carrying $(1-\eta)M$ for every past time. Reapply (7), (8) and Section 6 to any window with right endpoint $b_0\le0$ and its longer and shorter companions with that same endpoint. The bound (3) by $C_M(1+\log T)$ is uniform, and no continuation of the centre is needed. All constants in (11) are now uniform in $b_0$. In particular the moments of every order less than $2.05$ are bounded uniformly on the ancient interval.
## 7. Rigidity

Let $\mathcal S(t)=\int f(1-\log f)$, using zero for the integrand at zero. It is finite, uniformly so by (11) and the elementary bound $s(1-\log s)\le |v|s+\exp(-|v|)$ for $0\le s\le1$. As $\delta\downarrow0$ in (3), monotone convergence of the entropies and Fatou's lemma for the nonnegative squares give
$$
 \mathcal S(a)+\int_a^{b_0}D(t)\,dt\le\mathcal S(b_0),
$$
where $D$ uses the log gradient on $\{f>0\}$ and zero pair weight elsewhere. Hence $\int_{-\infty}^0 D<\infty$. Choose times tending to $-\infty$ with $D\to0$. At zeros of a nonnegative smooth density its spatial gradient vanishes.

The slices have a weakly convergent subsequence by the uniform moment and density bounds. Its limit has mass $M$ and density bounded by one. Pick three noncollinear support points and smooth weights about them sufficiently small that their barycentres stay noncollinear. On any fixed larger ball estimate (6) with $h=f$ and $D$ holds with fixed constants by the same proof. Subtracting at the three centres as above gives local $W^{1,1}$ bounds, hence strong local $L^1$ compactness. The tail bounds give convergence in mass, momentum and energy and also convergence of the entropies by the displayed elementary bound and boundedness of the integrand on compact sets.

For the limit $g$, each rotation field $(v-w)\times(\nabla_v-\nabla_w)$ annihilates $g(v)g(w)$ distributionally. Indeed testing against a compact smooth function before taking the limit costs at most $C\sqrt{D}$ by Cauchy–Schwarz. These fields generate rotations of the relative coordinate at fixed centre. Invariance follows by differentiating the pairing with a rotated test. For the characteristic function $p$ of $g/M$ this implies invariance of $p(x+y)p(x-y)$ under rotation of $y$, by orthogonality of the induced pair transformations. Near zero, $p$ admits a twice continuously differentiable logarithm by finite energy. Its Hessian at each nearby $x$ is scalar by differentiation in $y$ at zero. The mixed derivatives vanish, so each first derivative depends only on its own coordinate on a small cube. Equality of the three diagonal derivatives makes the common value constant. Thus $p$ is Gaussian near zero. For every $\xi$ use the pair $(\xi,0)$ and rotate its relative coordinate by a right angle to express $p(\xi)$ as a product at two radii $|\xi|/\sqrt 2$. This extends the same Gaussian globally. Zero variance is excluded by absolute continuity.

The limit therefore maximizes entropy at the conserved mass, momentum and energy. This follows by integrating the convex relative entropy with respect to that Gaussian, whose logarithm is a combination of the conserved observables. Since the limit is approached in entropy at times tending to $-\infty$ and entropy never decreases, every slice is that same Maxwellian. This completes the finite-mass proof.
## 8. A mass-free result for recurrent solutions

Assume only $\sup_{t\le0} W(t)<\infty$, in addition to the equation and $0\le f\le1$. We prove that for each fixed ball the **past-time average** of the log-gradient dissipation on pairs in that ball tends to zero. Consequently every stationary or time-periodic solution is zero or a stationary Maxwellian. More generally the same conclusion holds when every compact space-time piece returns up to arbitrary local $C^1$ error on a set of shifts of positive lower time density. This recurrence hypothesis is used only for the consequence. A time average by itself need not control the terminal slice.

Write $H=f(1-\log f)$, $e=\nabla\log f$ on the positive set, zero otherwise. All local entropy identities below are integrated in time. On compact time intervals the cutoff identities follow by first using $B_\delta$, then monotone convergence of $|\nabla f|_{K*f}^2/(f+\delta)$ and dominated convergence for the remaining local terms. Locally $H$ has weak gradient $-\nabla f\log f$ (zero at zeros), since bounded local second derivatives of a smooth nonnegative function imply $|\nabla f|\le C\sqrt f$ on smaller compact sets. With $\phi=\chi^2$, where $\chi$ equals one on the ball of radius $N$ and vanishes outside twice that radius, $|\nabla^j\chi|\le C N^{-j}$ for $j=1,2$, one obtains
$$
 \partial_t\int \phi H
 =\int \phi f |e|_{K*f}^2-\int\phi f^2
 +\int H\{(K*f):D^2\phi+2(b*f)\cdot\nabla\phi\}. \tag{12}
$$
Here $|x|_A^2=x\cdot A x$. The last drift coefficient follows from $B_\delta-fB_\delta'=h$. In the first two terms we may replace their difference by
$$
 D_\chi=\tfrac12\iint ff_*|\chi(v)e(v)-\chi(w)e(w)|_{K(z)}^2
$$
up to absolute error $C N^{-2}\iint_{B_{2N}\times B_{2N}}ff_*/|z|$. Indeed integration by parts in both variables in the cross term gives $\int\chi^2 f^2$ and errors with $\nabla\chi(v)\otimes\nabla\chi(w)$ or $b(z)$ contracted with $\chi(w)\nabla\chi(v)-\chi(v)\nabla\chi(w)$, the latter bounded in magnitude before contraction by $C|z|/N^2$.

Use dyadic $N$ and write $m_N(t)=\int_{B_{8N}} f\le C N$. The time average over $[-T,0]$ is denoted by an overbar. For arbitrarily large integers $j$ and $T$ we use windows with $T\ge N^4$, $N=2^j$. Bounds below are uniform over these windows. On a ball of radius $O(N)$,
$$
 \int f(1+|\log f|)^k\le C_k\{(1+\log N)^k m_N+N^{-5}\}
 \quad(k=1,2)
$$
when the ball lies in $B_{8N}$, by splitting at $f=N^{-12}$. Enlarged cutoffs used below fit inside $B_{4N}$. Formula (2) and the weighted tail give $\|K*f\|_{L^\infty(B_{4N})}\le C N^{2/3}$, and splitting the $|z|^{-2}$ kernel gives $\|b*f\|_{L^\infty(B_{4N})}\le C N^{1/3}$. Thus all the preceding second-derivative and cross-term errors are $O(N^{-1/3}(1+\log N))$. The averaged entropy boundary term is $O(N(1+\log N)/T)$. Using (12) once with a cutoff equal to one up to $3N$ and absolute values on the last terms yields the crude bound
$$
 \overline{\int_{B_{3N}} f |e|_{K*f}^2}\le C N . \tag{13}
$$

It remains to estimate $J=\iint H(v) f_*\, b(z)\cdot\nabla\phi(v)$. Split with a smooth relative cutoff $\rho(z)$ equal to one for $|z|\le\sqrt N$ and zero beyond $2\sqrt N$, with derivative $O(N^{-1/2})$. The far part obeys
$$
 |J_{\rm far}|\le C (1+\log N)\left(m_N/N+N^{-1}\right).
$$
For $w$ inside $B_{8N}$ use $|b|\le C/N$ on the far region, $m_N\le CN$ and the bound for $H$. Outside use $|z|^{-2}\le C/(N\langle w\rangle)$.

On the near region integrate $2b=(\operatorname{div}_v-\operatorname{div}_w)K$ by parts. Derivatives on $\rho$ cost at most the same far bound, and derivatives on $\nabla\phi$ are covered by the second-derivative errors. Using $\nabla H=(H-f)e$ the remaining terms of $2J_{\rm near}$ are
$$
 -\iint \rho H f_* \,\nabla\phi(v)\cdot K(z)(e-e_*)
 +\iint \rho f_*\,\nabla\phi(v)\cdot K(z)\nabla f(v).
$$
Integrate the last term once more in $v$. Apart from the already bounded errors, the resulting drift has $ff_*$ in place of $Hf_*$. Symmetrization gives the gradient difference and hence a second-derivative error. In the first term use $\nabla\phi=2\chi\nabla\chi$ and write
$\chi(v)(e-e_*)=\chi(v)e-\chi(w)e_*+(\chi(w)-\chi(v))e_*$. The first difference costs at most
$$
 \tfrac12 D_\chi+C N^{-2}\int_{B_{2N}} f(1+|\log f|)^2\operatorname{tr}(K*f)
 \le \tfrac12D_\chi+C N^{-1/3}(1+\log N)^2.
$$
The averaged absolute cost of the last difference is at most $C N^{-1/6}(1+\log N)$ by the square root of the second bound's error factor times the square root of (13) times $C N^{-1/2}$ from $|\chi(w)-\chi(v)|$ on this region. All differentiations here use compact kernels or the distributional divergence identities. Equivalently one can remove $|z|\le\epsilon$ first in the single integrations, whose diagonal boundary terms vanish since $K=O(1/|z|)$.

It follows that
$$
 \overline{D_\chi}\le C\{N^{-1/6}(1+\log N)^2+(1+\log N)\overline{m_N}/N\}.
$$
To take the limit fix a large lower index $j_0$, choose an upper index $j_1$ and then take $T\ge2^{4j_1}$. Since $\sum_{j\ge1} 2^{-j}m_{2^j}(t)\le C W(t)$ by geometric summation, there is an index in $[j_0,j_1]$ with $j\,2^{-j}\overline{m_{2^j}}\le C/\sum_{i=j_0}^{j_1}i^{-1}$. This can be made arbitrarily small for all sufficiently large $T$. The same $D_\chi$ bounds the nonnegative pair cost on any fixed ball inside $B_{2^{j_0}}$. This proves the average assertion.

If the local cost were positive on a pair of positive-density neighbourhoods over a short time interval, recurrence would give a positive lower average (integrate over shifts, then use Fubini). Thus it vanishes pointwise on the positive set in the recurrent case. On each positive component, differences of $\nabla\log f$ are parallel to velocity differences. Its Hessian is therefore a scalar matrix, constant on the component by equality of mixed derivatives. The exponential of this quadratic has no finite zero boundary, so the component is all space. The weight and boundedness force a negative quadratic coefficient. Each such Maxwellian, or the zero slice, has zero collision term, giving stationarity by smoothness. The time-periodic conclusion here uses the stated uniform bound on $W$. For a periodic solution with no identically zero slice, this bound also follows from periodicity and Section 2.
