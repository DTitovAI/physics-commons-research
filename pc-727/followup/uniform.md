# Confinement to one stream value on all escaping scales

**PC-727, partial result.** The last obstruction in this approach is an interface on the stream value of the obstacle. We do **not** exclude this interface. The proof uses the [base proof](../proof.md), particularly Proposition 2, and the curve argument of [the companion note](profile.md). The abandoned remote-cutoff estimate described in the [development record](../log.md) is not used.

## 1. The approximation and result

Fix one bounded smooth simply connected solid containing zero, viscosity $\nu>0$ and constant $b\ne0$. On the entire physical exterior consider
$$
-\nu\Delta u_R+(u_R\cdot\nabla)u_R+\nabla p_R+
\frac{\nu}{R^2}(u_R-b)=0,\quad
\operatorname{div}u_R=0,\quad u_R|_{\partial{\rm solid}}=0,\quad u_R-b\in H^1.
\tag{U1}
$$
Here $R\to\infty$ is a length parameter. There is no artificial circle. The added drag vanishes in the physical limit. Use the zero extension on the solid. There exist such smooth solutions with
$$
\|u_R\|_\infty+\|\nabla u_R\|_2+R^{-1}\|u_R-b\|_2\le C .
\tag{U2}
$$
Every locally converging subsequence gives a no-slip finite-Dirichlet solution of the original unforced problem. Write $a$ for its actual uniform velocity limit at infinity, using the exterior convergence theorem listed in [Sources](../sources.md).

Choose further subsequences and scales $s_k\to\infty$ with $0<s_k\le R_k$ and $s_k/R_k\to q\in[0,1]$. Take a locally strong $L^2$ limit $v$ of $v_k(z)=u_{R_k}(s_k z)$. Write $\omega=\operatorname{curl}v$ and $\nabla\psi=Jv$, $J(x,y)=(-y,x)$, $\psi(0)=0$.

**Claim.** On $\{\psi\ne0\}$,
$$
\omega\in H^1_{\rm loc},\qquad
\nabla\omega=-q^2{\bf1}_{\{\omega\ne0\}}\nabla\psi\qquad\text{almost everywhere}.
\tag{U3}
$$
In particular on each connected component of this open set the vorticity has a locally Lipschitz representative with gradient bounded by $q^2\|v\|_\infty$. For $q=0$ it is constant on each such component.

If $a\ne b$, some such limit is nonconstant. For each fixed unit vector $e$ and this limit, in coordinates $(x,y)$ along $(e,Je)$ set $w=v\cdot Je$. There is a set of lines of positive measure on which, at some point with $\psi=0$ and $w\ne0$, the one-sided vorticities satisfy
$$
-w[\omega]>0 .
\tag{U4}
$$
There is at most one jump on each connected interval of $w\ne0$ on almost every line. The level $\psi=0$ may have multiple connected components. This is a statement about hypothetical limits, not about observed discontinuities of a smooth solution at finite $R$.

## 2. Energy, pressure and speed

Use the fixed lift $H=b+h$ constructed in Section 6.1 of the base proof. Solve for $u_R-H$ in the $H^1$ closure of smooth compactly supported solenoidal exterior tests. For each fixed $R$ the sum of the Dirichlet form and $R^{-2}$ times the $L^2$ form is coercive there. With $\lambda=\nu/R^2$, testing a Galerkin projection against $u_R-H$ gives
$$
\nu\int|\nabla u_R|^2+\lambda\int|u_R-b|^2
=\nu\int\nabla u_R:\nabla h-\int((u_R\cdot\nabla)h)\cdot u_R
+\lambda\int(u_R-b)\cdot h .
\tag{U5}
$$
The convection pairing against $u_R-b$ vanishes by incompressibility and no slip, first for the lift plus compact perturbations and then by $H^1$ approximation of the perturbation. The same collar Hardy estimate as in the original proof bounds the middle term by $(\nu/2)\int|\nabla u_R|^2$. Young's inequality absorbs the other two terms up to a fixed constant for $R\ge1$. This is also the coercive estimate for the finite-dimensional residual, so Brouwer gives zeros. At fixed $R$ weak $H^1$ compactness and local strong $L^4$ convergence pass these equations to the limit. The weak form extends by density, since $u_R-b\in H^1\subset L^4$ and the constant drift is bounded. In particular (U5) holds for the solutions. The zero extension only adds a fixed term inside the solid to the squared difference norm. The pressure is single-valued by the equation against all compact solenoidal tests. Local stationary Stokes regularity gives smoothness in the fluid and up to the smooth wall.

On fixed physical neighborhoods of the solid, the velocity is uniformly bounded in $H^1$ by the wall condition and Poincaré. Local pressure modulo a constant is controlled in $L^2$ by the equation in $H^{-1}$ and a bounded right inverse of divergence on fixed smooth subdomains. As in Section 7 of the base proof, local Stokes estimates in $W^{2,4/3}$, including at the wall, give a uniform local speed bound. The drag is harmless there.

We next bound the pressure outside a fixed physical circle, uniformly modulo constants. Since the drag coefficient is constant,
$$
\Delta p_R=2\det\nabla u_R
$$
in the fluid. For the extended pair $u_R-b\in H^1(\mathbb R^2)$ take the whole-plane logarithmic potential $Q_R$ of twice its Jacobian, by compact smooth approximation. The Jacobian bound in Section 6.2 of the original proof gives $\|Q_R\|_\infty\le C\|\nabla u_R\|_2^2$. Also $\|\nabla Q_R\|_2\le C$ by integration by parts against the potential for compact approximants, using the zero integral of the Jacobian, and weak compactness.

The harmonic remainder $p_R-Q_R$ has a gradient bounded in $H^{-1}$ uniformly on any fixed annulus surrounding the solid, by the local estimates above. The mean-value property, tested with a fixed smooth radial bump inside this annulus, bounds that gradient uniformly on a fixed interior circle $S_A$. On the exterior of a smaller fixed circle it is in $H^{-1}$ for each $R$ with a possibly growing norm. Indeed the viscous term is a divergence of an $L^2$ field, $u_R\otimes u_R-b\otimes b$ is in $L^2$ for fixed $R$, and the drag is in $L^2$. Extend these distributions to $H^{-1}(\mathbb R^2)$ by extension of bounded functionals on $H^1_0$. Convolution with a fixed smooth unit-mass radial bump of sufficiently small support gives $L^2$ functions coinciding with the gradient everywhere outside $S_A$, by harmonicity. Thus the remainder has finite exterior Dirichlet integral. Its exterior harmonic expansion has no growing terms and no logarithmic term. After subtraction of its mean on $S_A$, inversion and the maximum principle bound it everywhere outside $S_A$ by its oscillation on $S_A$. This proves the uniform bound for $p_R$ there.

For fixed $R$, $u_R-b$ tends uniformly to zero at infinity. Interior Stokes estimates in $W^{2,4/3}$ on far unit balls give uniform Hölder continuity there for fixed $R$ from the $H^1$ perturbation, the pressure bound and the $L^{4/3}$ convection estimate. Uniform decay follows from square integrability. With $\Phi_R=p_R+|u_R|^2/2$ the exact head equation is
$$
\nu\Delta\Phi_R-u_R\cdot\nabla\Phi_R
=\nu(\operatorname{curl}u_R)^2+\lambda u_R\cdot(u_R-b).
\tag{U6}
$$
Choose a fixed high threshold for $\Phi_R$ exceeding the uniform values on $S_A$ and such that above it $|u_R|>|b|+1$ by the pressure bound. The superlevel set outside $S_A$ is then relatively compact for each $R$ and the right side of (U6) is nonnegative on it. The maximum principle excludes that set. This completes (U2).

## 3. Curl control across the open stream regions

For $s=s_k$, $R=R_k$ let $q_k=s/R$ and $\epsilon_k=\nu/s$. The scaled drag coefficient in momentum is $\epsilon_k q_k^2$, which tends to zero. The extensions and (U2) give local compactness, uniform local convergence of the stream functions $\psi_k$ normalized to zero on the solid, and a bounded Euler limit of finite global Dirichlet integral. Statements off the origin follow directly by testing. The removable point argument in Section 4 of the original proof applies as well.

The scaled vorticities $\omega_k=\operatorname{curl}v_k$ solve
$$
-\epsilon_k\Delta\omega_k+v_k\cdot\nabla\omega_k+
\epsilon_k q_k^2\omega_k=0 .
\tag{U7}
$$
Take $g$ smooth compactly supported off the value zero. Test (U7) with $\eta^2\omega_k$, $\eta=g(\psi_k)\chi_T$ where $\chi_T$ cuts off between radii $T$ and $2T$ with derivative $O(T^{-1})$. The test vanishes near the solid. After division by viscosity, the only convective error is at most $C_g\|v_k\|_\infty\|\omega_k\|_2^2/(\epsilon_k T)$. Send $T$ to infinity **for fixed $k$**. Integrating the diffusion term by parts and using Young gives
$$
\int g(\psi_k)^2\big(|\nabla\omega_k|^2+q_k^2\omega_k^2\big)
\le 4\int |g'(\psi_k)|^2 |v_k|^2\omega_k^2.
\tag{U8}
$$
For the left use Fatou and on the right the derivative of the radial cutoff vanishes in the weighted $L^2$ norm. This bound is uniform in $k$. It applies on a neighborhood of any compact set where $\psi\ne0$, by uniform convergence of the normalized streams. Thus $\omega$ is locally $H^1$ there and $v$ locally $H^2$, hence continuous there.

For almost every nonzero level of $\psi$, the transport equation and coarea imply that any component carrying nonzero vorticity is a regular cycle. This is Section 2 of [the companion note](profile.md). The argument needs only steady Euler, global bounded speed and finite enstrophy. On a regular tube of such cycles $\omega=F(\psi)$ with $F\in H^1_{\rm loc}$ in the level coordinate. For the exact scaled head, with $\nabla\psi_b=Jb$,
$$
J\nabla\Phi_k=-\epsilon_k\{\nabla\omega_k+q_k^2\nabla(\psi_k-\psi_b)\}
+\omega_k v_k .
\tag{U9}
$$
Pair in the tube with $\nabla H(\psi_k)$, with $H'$ supported strictly inside the level interval. The integrated left side vanishes separately on each boundary by the single-valued pressure, as in Section 3 of the companion note. The contribution of $\nabla\psi_b$ is zero as well. This constant vector has zero flux through each closed boundary and $H(\psi_k)$ is constant along each boundary. After cancellation of convection and division by $\epsilon_k$, use (U8), weak convergence of $\nabla\omega_k$ on the smaller tube and strong convergence of $\nabla\psi_k$ to get
$$
0=\int H'(t)\big(F'(t)+q^2\big)
\int_{\{\psi=t\}\ {\rm in\ tube}} |v|\,d\ell\,dt .
$$
Thus $F'=-q^2$ there. As before a countable subcover and coarea cover almost all points where $\psi\ne0$ and $\omega\ne0$. On the zero set of $\omega$ in this open region its gradient vanishes almost everywhere. This proves (U3). No assertion of continuity across $\psi=0$ has been used.

## 4. The signed jump and a quantitative identity

For each fixed direction choose the coordinates of (U4). On almost every line $w$ is locally absolutely continuous and $\partial_x\psi=-w$ with continuous one-dimensional derivative. On any component $I$ of $\{w\ne0\}$ the function $\psi$ is strictly monotone, hence can hit zero at most once. On the two sides of that point, or on all of $I$ if there is none, (U3) gives
$$
\partial_x\omega=q^2 w\,{\bf1}_{\{\omega\ne0\}} .
$$
The restriction is locally absolutely continuous there by the Sobolev property on the open set, using a countable cover by rectangles. Its derivative is uniformly bounded, hence one-sided limits at finite endpoints exist. On an infinite end this derivative has constant weak sign, so the finite $L^2$ norm of $\omega$ on the line forces its limit to be zero. At a finite endpoint of $I$ the factor $w$ vanishes. Integration by parts therefore gives
$$
\int_I\omega\,\partial_x w
=-q^2\int_{I\cap\{\omega\ne0\}} w^2
-w(x_*,y)[\omega]\,(x_*,y),
\tag{U10}
$$
where the last term is zero if the level is absent or the jump vanishes. For $q=0$ the first term is interpreted as zero. For $q>0$ the nonnegative integral is finite by truncating the formula and passing to the endpoints. The left sides are absolutely summable over $I$ on almost every line by Cauchy–Schwarz. On $\{w=0\}$ the derivative of $w$ vanishes almost everywhere.

As in (5) of [the companion proof](profile.md),
$$
\int_{\mathbb R^2}\omega\,\partial_x w=\|\partial_xv\|_2^2 .
\tag{U11}
$$
For nonconstant $v$ this is strictly positive in each fixed direction since an $x$-independent field of finite global Dirichlet integral is constant. Thus a positive-measure set of lines has a positive integral, and on each such line at least one interval has a positive left side in (U10). This proves (U4), including its sign. In particular the squared translation lower bound (2) of the companion proof persists, using the one-sided limits in place of constant labels. All these one-dimensional statements concern traces and do not assert smoothness of the whole level set.

A useful further fact is
$$
\omega\psi\ge0\quad\text{almost everywhere}.
\tag{U12}
$$
For a component $G$ of $\{\psi>0\}$, (U3) makes $\omega+q^2\psi$ locally constant on $\{\omega\ne0\}\cap G$, with $\omega$ locally continuous. If $\omega<0$ at some point of $G$, it is negative throughout the component of $\{\psi>t\}$ containing that point for all $t$ sufficiently close to its stream value from below. The justification and the analogous negative-stream case are given below.

In detail, let $C$ be the value of $\omega+q^2\psi$ at the negative-vorticity point and choose $t>0$ just below $\psi$ there with $C-q^2t<-\delta<0$. In the specified connected component $D$ of $\{\psi>t\}$ the set $\omega=C-q^2\psi$ is closed relative to $D$ by continuity, and open by local constancy since this equality forces $\omega<-\delta$. Thus $\omega<-\delta$ on $D$ and $D$ has finite area by finite enstrophy. Every superlevel in $D$ separated by a positive amount from $t$ is bounded. Otherwise there would be infinitely many disjoint disks of a common positive radius in $D$ by the global Lipschitz bound on $\psi$. The positive excess over $t$ also has finite supremum by the same disk argument. It follows that $\psi$ attains an interior maximum on $D$, impossible since $\Delta\psi=-\omega>\delta$ there. For $\psi<0$ apply this argument to $(-\psi,-\omega)$, which preserves (U3) and the Poisson identity. Finally $\omega=0$ almost everywhere on $\{\psi=0\}$ by Sobolev locality first for the stream and then for the velocity. This proves (U12).

## 5. Why a mismatch requires one of these limits

The scale $s=R$ now gives whole-plane limits. At that scale $\|v_k-b\|_2\le C$ by (U2), so a constant limit must equal $b$. Suppose that all profiles on $s_k\to\infty$, $s_k\le R_k$ are constant. With $H=\lfloor\log_2 R_k\rfloor$, take the dyadic means and fluctuations of Proposition 2 of the base proof. Then $m_H\to b$, since $2^H/R_k\in[1/2,1]$ and (U2) again bounds the global $L^2$ difference at those scales. Also
$$
\lim_{l\to\infty}\limsup_{k\to\infty}\max_{l\le j\le H}a_j=0 ,
$$
or an offending sequence of scales would have a nonconstant subsequential profile.

In the block proof the only differential test to change is Section 2.1. At scale $r=2^j$ the weak curl identity gains $+(\nu r/R_k^2)\int\Omega\phi$ on the right. Since $|\phi|\le C$ on a square of side $O(T)$, it costs at most $C\nu rT/R_k^2$. With $T=2^{d_j}/32$ and $d_j\le H-j$, this is $\le C/R_k\le C2^{-d_j}$, within (2). All other estimates use the global speed and gradient bounds, the extended solenoidal field and the stream normalization, which hold by (U2). There is no outer extension to perform.

One analytic detail changes in (7) of the original proof because the perturbation of the velocity now has unbounded support. Truncate the dyadic partition of the curl at both ends and use Biot–Savart on each finite sum. As the truncations increase, the curls converge globally in $L^2$. The reconstructed gradients converge in $L^2$ to the gradient of the extended field by Plancherel, since the multipliers for the derivatives of Biot–Savart are bounded and the extended field is solenoidal with $u_R-b$ in $H^1$. On each fixed rescaled annulus the velocities minus their weighted means therefore converge in $L^2$ by Poincaré. This proves the same estimate without needing convergence of an unnormalized velocity integral at infinity.

Consequently (1) of the base proof implies $m_l\to b$ in the iterated limit, first $k\to\infty$ at fixed $l$, then $l\to\infty$. The same iterated limit is $a$ by local physical convergence and convergence at infinity. This proves the required implication by contraposition.

Conversely if $a=b$, (U5) and the exterior power identity used in the original Section 7 give tightness of the physical gradients. The new term $\lambda\int(u_R-b)\cdot h$ tends to zero by the fixed support and the local bounds. The nonnegative drag term on the left can be dropped in the upper bound for the gradient norm. All escaping profiles are then constant. This also justifies the criterion (7) of the companion note for (U1), with $0<s_k\le R_k$, $s_k\to\infty$ in place of strictly intermediate scales.

## 6. Precise remaining question

For one fixed direction $e$, can one exclude (U4) on the stream value zero for every scaled limit of one family (U1)? By (U3)–(U11) this would suffice. The reference to *one* direction is essential for economy, since any nonconstant limit must exhibit the signed jump in every fixed direction. Merely proving (U12) cannot help with its sign. If $w>0$ at a crossing then $\psi$ decreases there, so (U12) already allows precisely a drop from nonnegative to nonpositive vorticity. The smooth viscous example in [Section 6 of the companion note](profile.md) also realizes the adverse sign locally, without finite global energy or the physical wall. The global selection of the traces at stream value zero is the unsolved issue.
