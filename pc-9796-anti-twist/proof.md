# A sharp anti-twist budget for local stretching and its creation by the flow

Denis Titov · Independent researcher · PC-9796

## 1. Result

Fix the point $x$ and time of a smooth three-dimensional incompressible flow. Put $M=|\omega(x)|>0$, $e=\omega(x)/M$. Use this **constant** axis for all derivatives on this ball. For a smooth vector field $v$, measure
\[
 H(v)=\partial_e(e\cdot\nabla\times v).
\]
This measures the change with height of transverse circulation per unit area. It involves neither the strain nor the Biot–Savart integral. Section 3 gives a version in terms of the unit direction field. Section 4 produces the sign dynamically.

Suppose at the point of interest, for $0<a\le R_0$, $A>0$, $B\ge0$, $0\le\delta\le1$,
* $H(\omega)\le B$ in $B_{R_0}(x)$,
* $H(\omega)\le-A$ on a measurable subset of $B_a(x)$ of volume at least $(1-\delta)|B_a|$.

For $0<R\le R_0$ set
\[
 F(s)=5s^2-5s^3+s^5,\quad f(s)=F(\min(s,1))\quad(s\ge0),\qquad
 q=f(a/R)-f(\delta^{1/3}a/R).
\]
Then
\[
 P^L(x;R)\ \le\ \frac{M^2 R^2}{10}\,[B-(A+B)q]. \tag{1}
\]
Taking the positive part on both sides gives a **sharp** cap under the two conditions, for every cutoff, even among smooth solenoidal initial data for the unforced equations. Here sharp means a supremum at fixed $M,A,B,\delta,a,R_0,R$. Sharpness does not refer to additional amplitude or direction restrictions.

In particular the positive part vanishes if $q\ge B/(A+B)$. For $\delta=0$ and $B>0$ this holds up to $R=a/F^{-1}(B/(A+B))$ within the tested range, using the increasing branch on $[0,1]$. For $B=0$ it holds throughout. At $R=a$ and $\delta=1/64$, $q=1-F(1/4)=783/1024$ (so $A=B>0$ suffices). With unknown holes a smaller cutoff need not be better. In fact the entire guaranteed improvement can disappear for $R\le\delta^{1/3}a$. Writing $A=M A_0/a^2$, $B=M B_0/a^2$ exhibits the factor $M^3(R/a)^2/10$. The result applies simultaneously on any high-vorticity set on which these tests hold, with point-dependent parameters.

## 2. Proof and optimality

Translate $x$ to zero, take $e=e_3$, and let $L_R(v)$ be the integral in the question with $v$ in place of the displaced vorticity, so $P^L=M^2 L_R(\omega)$. For positive $z,\rho$ and $\rho^2+z^2\le R_0^2$, Stokes' theorem on two horizontal disks and vertical integration give
\[
 \overline{v_\theta}(\rho,z)-\overline{v_\theta}(\rho,-z)
 =\frac{1}{2\pi\rho}\int_{D_\rho\times[-z,z]} H(v)\,dy . \tag{2}
\]
The bars are angular averages. Thus a hole-free core forces the odd part of the mean swirl to be at most $-A\rho z/2$ inside it. These are exactly the angular and reflection components seen by $L_R$. If the swirl is axisymmetric and odd in height, this is pointwise anti-twist. The test also works with arbitrary invisible modes.

The radial potential extended by zero outside $r\le R$ is
\[
 G_R(r)=\frac1{4\pi}\left(\frac1r-\frac{3}{2R}+\frac{r^2}{2R^3}\right).
\]
Both its value and its radial derivative vanish at the cutoff. In coordinates $y_1,y_2,z$, the mixed derivatives $\partial_{jz}G_R$ are the principal values of $3y_j z/(4\pi r^5)$ inside, $j=1,2$. Indeed the inner boundary term involving a derivative of the test field is $O(r)$ and the constant part of the other term integrates to zero by reflection. The outer boundary gives zero. Since $\rho v_\theta=y_1v_2-y_2v_1$, two integrations by parts give
\[
 L_R(v)=\int G_R(|y|)\,H(v)(y)\,dy . \tag{3}
\]
One may also read $H(\omega)=-\Delta S_{ee}$ from incompressibility. In particular (3) is consistent with $L_R(\omega)=S_{ee}(x)-\fint_{B_R(x)}S_{ee}$ by the distributional Laplacian of $G_R$.

The potential is nonnegative and decreasing up to the cutoff, and its mass on $B_b$ is $R^2 f(b/R)/10$ by integration. Among exceptional sets of volume at most $\delta|B_a|$ inside $B_a$, the centered ball $B_{\delta^{1/3}a}$ removes the most mass. This follows by exchanging the parts outside and inside its boundary, comparing to the boundary value of $G_R$ (zero volume is immediate). Integrating the two ceilings proves (1). Also $F'(s)=5s(1-s)^2(s+2)$.

For sharpness prescribe a smooth radial $h$ bounded between $-A$ and $B$, equal to $-A$ on $\delta^{1/3}a\le r\le a$ and equal to $B$ outside arbitrarily thin collars of this shell and the shell itself. Take smooth transitions in $r^2$, constant near zero. For $\delta=1$ use $h=B$. In the tested ball put
\[
 \omega=M e_3+e_\theta\,\frac1\rho\int_0^\rho s\int_0^z h(\sqrt{s^2+t^2})\,dt\,ds .
\]
This is smooth on the axis by substituting $s=\rho u$, is divergence free and has $H(\omega)=h$ by differentiating. Cut the swirl off radially outside the ball and realize the constant part by the curl of a cut-off $(M/2)e_3\times y$. The resulting compactly supported solenoidal vorticity is the curl of $u=\nabla\times(-\Delta)^{-1}\omega$ on $\mathbb R^3$. This velocity belongs to every nonnegative integer Sobolev space (the low-frequency bound $O(|k|^{-1})$ is square integrable). It supplies smooth local Euler and Navier–Stokes data. Dominated convergence in (3) proves the asserted supremum, including after taking the positive part.

## 3. What the sign buys

Write $\xi=\omega/|\omega|$ wherever defined. Use zero in integrands multiplied by zero vorticity. For comparison the usual absolute angular estimate is
\[
 U(b)=\frac{3 M^2}{8\pi}\int_{B_b}\frac{|\omega|\,|e\times\xi|}{r^3}\,dy
\]
since $|\rho z|\le r^2/2$. This also precedes estimates replacing angular misalignment by its unsigned modulus of continuity. One may always take the smaller of $U(R)$ and the positive part of (1). For a hole-free core and $R\ge a$ one has the further bound
\[
 (P^L)_+\le [U(R)-U(a)-M^2 A a^2/10]_+. \tag{4}
\]
Indeed the kernel on the remaining annulus is unchanged. This is strictly below $U(R)$ if $U(R)>0$. Inside the hole-free core the cap is zero. On the two fields $M e_3\pm c\rho z e_\theta$, $c>0$, magnitudes and even all pairwise unsigned angles are identical, since the fields differ by a fixed orthogonal transformation of the values. Yet $P^L=\pm M^2 c R^2/5$. The negative example gives zero positive part while *any* bound based only on these unsigned data must allow the positive value.

For a variant based on vortex-line geometry, require $\omega$ nonzero in the ball, and apply the two tests to $H(\xi)$ with constants $A_d,B_d$. If
\[
 \big||\omega|-M\big|\le M D(r/a)^\beta,\qquad |e\times\xi|\le C(r/a)^\alpha,
 \quad D,C\ge0,\quad \alpha,\beta>0,
\]
then
\[
 (P^L)_+\le M^3\left[\frac{R^2}{10}(B_d-(A_d+B_d)q)
        +\frac{DC}{\alpha+\beta}(R/a)^{\alpha+\beta}\right]_+ . \tag{5}
\]
Indeed subtract $M L_R(\xi)$ from $L_R(\omega)$ and integrate absolutely. The average of $3|n_3|\sqrt{1-n_3^2}$ on the unit sphere is one. At a smooth nonzero local maximum of magnitude one can use $\beta=2,\alpha=1$ locally. Thus a strictly negative directional ceiling on a full core suffices at small cutoffs without differentiating the amplitude. The test is nonvacuous even at a strict maximum. For example take locally
\[
 \omega_z=M-b(\rho^2+z^2),\quad \omega_\rho=b\rho z,\quad \omega_\theta=-c\rho z,\quad b,c>0 .
\]
Its divergence vanishes, $|\omega|=M-br^2+O(r^4)$ and $H(\xi)(0)=-2c/M$.

## 4. A sufficient test on the initial velocity alone

There are actual solutions which develop this sign starting from zero local stretching for every tested cutoff. Here is a quantitative short-time result on $\mathbb R^3$ uniform in $0\le\nu\le\nu_*$. Use smooth divergence-free data of finite $H^9$ norm, with the following form near the closed ball $B_a(0)$:
\[
 u_{0,h}=-\sigma y_h/2+J\nabla_h\psi(y_h,z),\quad
 J(p,q)=(-q,p),\quad u_{0,3}=\sigma z.
\]
Assume $u_0(0)=0$, $\omega_0(0)=M_0 e_3$ with $M_0>0$, and $\Delta\omega_{0,h}(0)=0$. A sufficient curvature condition is
\[
 2\partial_z^2 \det D_h^2\psi\le-\Gamma<0\quad\text{on }B_a. \tag{6}
\]
Then with the actual time-dependent central axis, at the fixed point zero,
\[
 P^L(0;R,0)=0,\qquad P^L(0;R,t)\le-|\omega(0,t)|^2\,\Gamma t R^2/20
 \quad(0<R\le a,\ 0<t\le T_*). \tag{7}
\]

**Initial derivative.** For the fixed axis $e_3$ we have $H=-\Delta\partial_z u_3$, initially zero. With $\Delta p=-\mathrm{tr}((\nabla u)^2)$, the horizontal traceless contribution $J D_h^2\psi$ has trace of its square equal to $-2\det D_h^2\psi$. The lower left block of $\nabla u_0$ vanishes. Consequently $\Delta p_0=2\det D_h^2\psi-3\sigma^2/2$. In the third component of the momentum equation the initial advection is $\sigma^2 z$ and the initial viscous term vanishes. Hence
\[
 \partial_t H_{e_3}(\omega)|_{t=0}=\partial_z^2\Delta p_0=2\partial_z^2\det D_h^2\psi .
\]
This calculation eliminates the exterior harmonic pressure. Also $\omega_{0,h}=-\nabla_h\partial_z\psi$ vanishes at zero, so $\partial_z u_{0,h}(0)=0$. The vorticity equation now gives $\partial_t\omega_h(0,0)=0$.

**An explicit interval.** In fixed nondimensional units use $d\mu=dk/(2\pi)^3$, $\widehat v(k)=\int e^{-ik\cdot y}v(y)\,dy$, and
\[
 Y_s(v)=\|(1+|k|)^s\widehat v\|_{L^2(d\mu)},\quad N_j(v)=\|(1+|k|)^j\widehat v\|_{L^1(d\mu)} .
\]
Put $K=9\cdot 2^8$, $U=2Y_9(u_0)$, $V=U^2+\nu_* U$, $W=(2U+\nu_*)V$. Take
\[
 T_*=\min\left\{\frac1{KU},\ \frac{M_0}{2V},\
                  \frac{\Gamma}{W(1+8U/M_0)}\right\}. \tag{8}
\]

Here are details ensuring uniformity and tracking the axis. By Cauchy–Schwarz $N_7\le Y_9$ since $\int(1+|k|)^{-4}d\mu=1/(6\pi^2)$. For $s=9$, $w_s(k)=(1+|k|)^s$,
\[
 |w_s(k)-w_s(l)|\le s2^{s-2}|k-l|\big(w_{s-1}(k-l)+w_{s-1}(l)\big)
\]
by the mean value theorem and convexity. In the $Y_s$ energy identity the viscous term is nonpositive, pressure drops out, and transport of $w_s(D)u$ integrates to zero. The remaining commutator has the weight difference above times $|\widehat u(k-l)|\,|l|\,|\widehat u(l)|$. For the first summand use $L^2$ on the $k-l$ factor and $L^1$ on the $l$ factor, reversing them for the second. Young's inequality gives $Y_9'\le K Y_9 N_1\le K Y_9^2$. Thus $Y_9\le U$ up to $1/(KU)$ by local Sobolev existence and the standard continuation criterion for smooth Euler and Navier–Stokes. The estimate also follows on Fourier truncations before passing to the classical solution.

The weights in $N_j$ are submultiplicative, the Leray projector has operator norm at most one and each derivative costs one power. The projected equation and its time derivative give $N_5(u_t)\le V$, $N_3(u_{tt})\le W$. The same powers control curls with constant one by $|k\times v|\le |k|\,|v|$. Thus $|\omega(0,t)|\ge M_0/2$ and $\omega_3(0,t)\ge M_0/2$ in (8). Taylor's formula gives $|\omega_h(0,t)|\le Wt^2/2$. The unit axis $e(t)$ therefore satisfies $|e(t)-e_3|\le2Wt^2/M_0$ by normalization. In Fourier variables $H_e(\omega)$ contracts the unit axis twice against a symbol bounded by $|k|^3$ on velocity. Changing the axis costs at most $2U|e(t)-e_3|$. Combining this with the fixed-axis second time derivative bound yields
\[
 H_{e(t)}(\omega(t))\le -\Gamma t+W(1/2+4U/M_0)t^2\le-\Gamma t/2 .
\]
Equations (1) and (3) imply (7).

**Example with increasing total vorticity.** For $b,c,\ell>0$ set
\[
 \psi=\tfrac12(b y_1^2+c y_2^2)(1-z^2/(2\ell^2)).
\]
Here $M_0=b+c$ is arbitrary, the transverse Laplacian condition holds, and the left side of (6) equals $-4bc/\ell^2+6bc z^2/\ell^4$. Take $a\le\ell/\sqrt3$, $\Gamma=2bc/\ell^2$. Distinct $b,c$ give a nonaxisymmetric example. Extend the displayed velocity by taking the curl of a smooth radial cutoff times $-y\times\int_0^1 s u_0(sy)\,ds$, with cutoff one near the tested ball. This vector potential formula follows by differentiating $s^2u_0(sy)$. The extension is compact and solenoidal.

If $b=c$, the extension preserves rotations around the axis and reflection in $z=0$. Uniqueness preserves these symmetries, so the axis remains $e_3$ on (8), and vorticity, being axial, has odd azimuthal component. The initial azimuthal vorticity vanishes everywhere inside the ball. Equation (2) gives $\omega_\theta(\rho,z,t)\le-\Gamma t\rho z/4$ there for positive $z$. Thus actual pointwise anti-twist is generated.

For either choice of $b,c$, $\partial_t\omega_3(0,0)=M_0(\sigma-\nu/\ell^2)$. Choose $\sigma>\nu_*/\ell^2$. For $0<t\le\min(T_*, M_0(\sigma-\nu_*/\ell^2)/W)$ the axial component exceeds $M_0$ by at least $t M_0(\sigma-\nu_*/\ell^2)/2$. Hence total amplification can coexist with local attenuation. In fact its derivative is strictly positive in the axial component for times strictly below this last bound. No inference of long-time regularity or control of the exterior strain is made.
