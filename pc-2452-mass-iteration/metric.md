# A locally convergent static Einstein–Vlasov iteration at prescribed Komar mass

## Theorem R

Fix a physical mass $M>0$ in geometric units, particle rest mass one. For all sufficiently small $\gamma>0$ and $|\lambda|$ sufficiently small take the prescribed profile, up to the single amplitude determined anew at each step,
$$\Phi(\mathcal E,\mathcal L)
=\left(-1-\frac{\mathcal E-1}{\gamma}\right)_+^3
\left[1+\lambda^2\gamma\,\mathcal L^2/M^2\right].$$
$\mathcal E$ is the conserved Killing energy with lapse one at infinity, $\mathcal L$ the conserved axial momentum. In particular the energy cutoff $1-\gamma$ is fixed **before** iteration. The reduced static metric map below has a locally unique fixed point near the indicated Newtonian seed and its iterates converge locally geometrically. For $\lambda\ne0$ the state is genuinely nonspherical, static and even in axial momentum. Section 6 also gives a direct spherical update and existence proof for $\lambda=0$. There is no assertion about rapidly rotating stars, arbitrary profiles, a prescribed normalization in addition to $M$, or global convergence in relativity.

We use the static reduction, regularity estimates and coordinates of [Andréasson, Kunze and Rein (AKR), §§2–6](https://arxiv.org/abs/1006.1225). The modifications are infinity normalization, normalization of matter with the **trial** Komar integral, and an analysis of the spectrum of the resulting iteration. We give the constraint check explicitly. The existence of near-spherical static metrics per se is classical.

## 1. Variables and map

Use dimensionless meridian coordinates $(s,z)$, $s$ cylindrical radius, and angle $\varphi$. Write $b=M/\gamma$, $u=\gamma\nu$, $\mu=\xi-u$, $H=s+h=sB$. The static line element is
$$-e^{2u}dt^2+b^2\left[e^{2\mu}(ds^2+dz^2)+H^2e^{-2u}d\varphi^2\right].$$
For local orthonormal spatial momentum $\sqrt\gamma v$, put
$$W=\sqrt{1+\gamma |v|^2},\quad \mathcal E=e^u W,\quad
\mathcal L=b\sqrt\gamma He^{-u}v_3,\quad
F=\left(-1-\frac{e^uW-1}{\gamma}\right)_+^3(1+\lambda^2H^2 e^{-2u}v_3^2).$$
Here $v_3$ is azimuthal and $v_1,v_2$ are meridional. Use the continuous limit $\nu+|v|^2/2$ for the energy quotient at $\gamma=0$. Define
$$D=\int FW\,dv,\quad p_i=\int Fv_i^2/W\,dv,\quad
S=e^{2\mu}(D+\gamma\sum_i p_i),\quad J=\int_{\mathbb R^3} B S\,dx,\quad A=1/J.$$
The physical distribution is $A F/(b^2\sqrt\gamma)$. Changing momentum variables gives physical energy density $A\gamma D/b^2$ and principal pressures $A\gamma^2 p_i/b^2$. Multiplying their sum by the lapse and spatial volume element yields Komar mass $A\gamma b J=M$ on every trial. This is the static matter integral, not an assumption that a trial metric already solves the field equations. Spatial integrals use $dx=s\,ds\,dz\,d\varphi$.

Use the following simultaneous update (all right hand sides at the old trial). $\Delta_3$ is flat in three dimensions, $\Delta_2$ flat in the meridian plane. Solve by the decaying Newton and logarithmic potentials respectively:
$$\Delta_3\nu^+=4\pi A S-\nabla\log B\cdot\nabla\nu,\qquad
\Delta_2 h^+=8\pi\gamma^2 H A e^{2\mu}(p_1+p_2).$$
Extend the second source oddly in $s$. Its integral vanishes. The fundamental solutions are $-1/(4\pi|x|)$ and $(2\pi)^{-1}\log|x|$. For subscripts denoting partial derivatives set
$$X=\tfrac12(H_{ss}-H_{zz})+H(u_s^2-u_z^2),\qquad Y=H_{sz}+2H u_s u_z,$$
$$\xi^+(s,z)=\log H_s(0,z)+\int_0^s
\frac{H_s X+H_z Y}{H_s^2+H_z^2}(t,z)\,dt.$$
At a fixed point these are AKR (2.10)–(2.13). The first gives $\mathrm{div}(B\nabla\nu)=4\pi A BS$, consistent with the mass coefficient at infinity.

## 2. Domain and differentiability

Use AKR's spaces near $(\nu_*,0,0)$, taking the closed subspace $\nu(\infty)=0$. Fix $0<\alpha<1/2$, $0<\beta<1$. All variables are even in $z$. Use the sum of

* axisymmetric $C^{3,\alpha}(\mathbb R^3)$ norm of $\nu$ plus $\|(1+|x|)^{1+\beta}\nabla\nu\|_\infty$,
* odd-in-$s$ $C^{4,\alpha}(\mathbb R^2)$ norm of $h$ plus $\|(1+|x|)^2\nabla(h/s)\|_\infty$,
* axisymmetric $C^{2,\alpha}$ norm of $\xi$ on the cylinder $s<R_0$, with $R_0$ a fixed sufficiently large number.

The seed is minus the potential $P$ of Theorem S for $a=M_{\rm dimensionless}=1$, $k=3,\ell=0$. In particular $-\nu_*=1/r$ for $r\ge1$, $r=|x|$. Choose e.g. $R_0=4$. In a sufficiently small ball, uniformly at small parameters, matter vanishes already for $r\ge 3$, allowed velocities stay bounded, $J$ stays positive, $B,H_s>1/2$ and $|\nabla H|$ is bounded away from zero. Only the cylinder values of $\xi$ enter the sources. At a fixed point its integral formula extends it everywhere.

Here are details for applying AKR's mapping estimates to this change of data. Matter factors can be computed on the fixed unit velocity ball after scaling by $\sqrt d$, with
$$d=\big((1-\gamma)^2e^{-2\gamma\nu}-1\big)/\gamma,\qquad d|_{\gamma=0}=-2(1+\nu).$$
For $d>0$ the energy factor before cubing equals $e^{2u}(d-|v|^2)/(1-\gamma+e^uW)$. Consequently $D$ and $p_i$ are $d_+^{9/2}$ and $d_+^{11/2}$ times smooth factors, respectively, smooth through $d=0$ after factoring (odd powers of scaled velocities do not enter). Dependence on $H$ is through $H^2$. This yields continuous first derivatives of the sources in the required $C^{1,\alpha}$ and $C^{2,\alpha}$ spaces, continuously in the parameters. Division of odd $h$ by $s$ uses the integral of $h_s$ on a radial segment. The scalar $J$ is continuously differentiable by compact support. The same holds for $A$. The decaying potentials of these sources have the stated weighted bounds by the compact supports and odd cancellation for $h$. Removing AKR's center subtraction changes only a bounded scalar functional times a constant in the ambient lapse space, and our output tends to zero at infinity.

For the other terms use AKR Lemmas 3.1–3.2, 4.2 and 5.1. The gradient product has size $O((1+r)^{-3-\beta})$ including for its linearizations, with bounded $C^{1,\alpha}$ norm. The Newton potential estimate used there is unchanged. The integrand for $\xi^+$ is odd in $s$, has two Hölder derivatives on the bounded-radius cylinder and depends smoothly on the indicated derivatives when $H_s>1/2$. Its integral is even and regular at the axis. Thus the map is continuous in $(\gamma,\lambda)$ with continuous Fréchet derivative in the metric variables. This argument uses no positive sign condition on the numerical cutoff energy at infinity.

## 3. The new spectral point

At $(\gamma,\lambda)=(0,0)$ the seed is fixed by construction. Put $y=-\nu_*-1$ on the unit ball, $n=9/2$, $\rho=C y^n$ there, with $C$ chosen to give unit mass. Extend the density by zero. Put $d_1=nC y^{n-1}$ on the ball, zero elsewhere. Write $N$ for whole-space convolution by $1/|x|$. The derivative of the lapse component with respect to the lapse alone is
$$Lz=N\left(d_1z-\rho\int d_1z\,dx\right).$$
The signs come from the minus in the potential and the decreasing energy profile. The second term differentiates the denominator. This operator is compact on the lapse space by local Hölder compactness with a spare derivative on the source and uniform differentiated Newton tails (as in AKR Lemma 6.2). In the order $h,\xi,\nu$ the derivative of the entire map is block lower triangular with diagonal $0,0,L$: the $h$ component has a factor $\gamma^2$, and at zero the $\xi$ component only sees $h$. All off-diagonal blocks are bounded.

We show **every nonzero eigenvalue of $L$ has modulus below one**. Project a complex eigenfunction onto a nonzero spherical harmonic component. The operator is radial and preserves components. Degree one is absent by axial symmetry and $z$-reflection.

### Radial component

The radial output has zero exterior potential by the integral subtraction. Thus a radial eigenfunction at eigenvalue $\eta\ne0$ vanishes at and beyond the unit boundary. With $G$ as in Theorem S, inside the ball
$$Lz=G(d_1 z)-y\int d_1z,\qquad G(d_1y)=ny,\quad Ly=0.$$
Choose a multiple of $y$ to add to $z$ to get $w$ orthogonal to $y$ in $L^2(d_1 dx)$. It is nonzero. Since $Gd_1$ is symmetric for this pairing and preserves that complement, projecting the eigen-equation gives $G(d_1w)=\eta w$. Thus $\eta>0$ and
$$\eta\int |\nabla w|^2=4\pi\int d_1|w|^2.$$

The positive $y$ minimizes the radial Dirichlet quotient $\int|\nabla v|^2/\|v\|_{n+1}^2$. Indeed compact embedding yields a nonnegative radial minimizer, positive inside by its Euler equation, and the initial-value scaling in Theorem S gives a unique positive radial shape. Differentiating the quotient twice at $y$ along real tangent directions $\int y^n w=0$ gives $\int|\nabla w|^2\ge4\pi\int d_1|w|^2$ (apply separately to real and imaginary parts). Hence $\eta\le1$. For equality the regular radial solution of $-\Delta w=4\pi d_1 w$ is a multiple of
$$2y/(n-1)+r y'(r),$$
by differentiating Lane–Emden dilation and uniqueness of the central linear equation. This function equals $y'(1)=-1$ at the boundary, excluding equality.

### Degrees $j\ge2$

The subtraction vanishes. A radial coefficient $v$ of a harmonic of degree $j$ satisfies
$$-(r^2 v')'+j(j+1)v=(4\pi/\eta)r^2d_1 v,$$
regular at zero and decaying like $r^{-j-1}$ outside. The function $p=\nu_*'>0$ solves the degree-one equation with eigenvalue one by differentiation of the radial seed. It behaves like a positive multiple of $r$ at zero and equals $r^{-2}$ outside. The ground-state identity is
$$\int_0^\infty (r^2|v'|^2+2|v|^2-4\pi r^2d_1|v|^2)\,dr
=\int_0^\infty r^2p^2|(v/p)'|^2 dr\ge0.$$
Integrate by parts, with the boundary term $r^2(p'/p)|v|^2$ vanishing at both ends. The coefficient $j(j+1)>2$ gives strict inequality for the full degree-$j$ energy, so $0<\eta<1$.

## 4. Local convergence

Compactness of $L$ excludes nonzero spectral accumulation, so the full derivative $D_*$ has spectral radius less than one (invert triangularly outside the diagonal spectra). Choose $q$ strictly between that radius and one. The norm $\sup_{m\ge0}q^{-m}\|D_*^m v\|$ is equivalent by the spectral radius formula and gives operator norm at most $q$. By derivative continuity a sufficiently small closed ball there around the seed has a common Lipschitz constant $q'<1$ at all sufficiently small parameters. The displacement of its center tends to zero and can be made less than $(1-q')$ times the radius. This proves invariance, existence, local uniqueness and geometric convergence for the simultaneous update, with no damping.

## 5. Check of the remaining field equations and symmetry

Extend $\xi$ at the fixed point by the integral above. The Newton and odd logarithmic potentials give the decay in AKR Lemma 4.2. In particular $\nu=O(1/r)$, $\nabla\nu=O(1/r^2)$, $B-1=O(1/r^2)$ and $D^j h=O(r^{-1-j})$ for $j=0,1,2$ at infinity. The integral gives the regular axis condition $\xi(0,z)=\log B(0,z)$. The matter tensor is divergence free by the invariant ansatz. We spell out propagation of the constraints to avoid assuming that solving three of the metric equations suffices.

Use dimensionless coordinates (rescaling time by $b$ and absorbing $b^2$ in the sources). Write $E=G_{\rm Einstein}-8\pi T$ for the residual. The first two elliptic equations give $E_{ss}+E_{zz}=0$ and $E^t{}_t=E^\varphi{}_\varphi=\tau$ by the static reduction (AKR §8). Indeed, for a metric with two orthogonal fibers of log factors $u,\log H-u$, the two mixed Ricci fiber entries are $-e^{-2\mu}H^{-1}\operatorname{div}_2(H\nabla_2 f)$ for the respective log factors $f$. Apply the lapse equation and then the equation for $\Delta_2 H$ to obtain the two trace-reversed equations. All cross-fiber and base-fiber terms vanish.

The trace-free base equations, using $p_1=p_2$, read
$$H E_{ss}=H_s\xi_s-H_z\xi_z-X,\qquad
H E_{sz}=H_z\xi_s+H_s\xi_z-Y.$$
These follow by taking the trace-free part of
$\mathrm{Ric}_{\rm base}-\mathrm{Hess}_{\rm base}\log H-du\otimes du-d(\log H-u)\otimes d(\log H-u)$.
By the $\xi$ update, $(a_1,a_2)=H(E_{ss},E_{sz})=\sigma(-H_z,H_s)$. Divergence of the residual gives
$$\partial_s a_1+\partial_z a_2=e^{2\mu}\tau H_s,\qquad
\partial_s a_2-\partial_z a_1=e^{2\mu}\tau H_z.$$
The trace-free base cancels the derivatives of its conformal factor. These identities hold distributionally away from the axis by smooth approximation of the metric locally in $C^2$. Project perpendicular to $\nabla H$ to get
$$|\nabla H|^2\partial_s\sigma+H_s\Delta_2H\,\sigma=0.$$
The continuous residual on the regular axis implies $\sigma(0,z)=0$. The equation has continuous coefficients and nonzero leading coefficient, so integrating in $s$ gives $\sigma=0$, then $\tau=0$. This proves the full equations. The two base identities now give $|\nabla\xi|=O(r^{-3})$. Using the axis value and integrating along large meridian semicircles gives $\xi=O(r^{-2})$. The metric is asymptotically flat.

For $\lambda\ne0$ in the occupied region off axis, $p_3-p_1>0$. In the angular correction the integrand after exchanging components 1 and 3 and averaging is proportional to $(v_3^2-v_1^2)^2/2$ times a positive radial weight. On the axis the pressure is isotropic. A spherically symmetric static body has equal tangential pressures, with a simple spatial stress eigenline, if present, in the radial direction. Here the simple eigenline is along circular axial orbits on an open set. Equivalently a rotation orbit sphere meeting that set would have to carry the same eigenvalues up to the axis, where they coincide. Thus spherical symmetry is impossible.

## 6. Direct spherical construction

For clarity, a second update realizes the spherical case independently in areal radius $br$. Use lapse $e^{\gamma\nu}$ and radial coefficient $(1-2\gamma m/r)^{-1}$ in dimensionless lengths. Set $\lambda=0$, $p=p_1=p_2=p_3$ and use $D,p$ of §1. Take bounded continuous radial $\nu$ tending to zero, and continuous $m$ with finite limit and $m=O(r^3)$ at zero, in the norm
$\|\nu\|_\infty+\sup_{r>0}(1+r^{-3})|m(r)|$. On the open domain with positive lower bound on $1-2\gamma m/r$, nonempty matter and positive integral, put
$$A^{-1}=4\pi\int_0^\infty r^2
\frac{e^{\gamma\nu}(D+3\gamma p)}{\sqrt{1-2\gamma m/r}}\,dr.$$
This gives the prescribed trial Komar mass. Update by
$$m^+(r)=4\pi A\int_0^r t^2D(t)\,dt,\qquad
\nu^+(r)=-\int_r^\infty
\frac{m^+(t)+4\pi\gamma t^3 A p(t)}{t^2(1-2\gamma m^+(t)/t)}\,dt.$$
Require also the updated denominator bounded away from zero. These are the static spherical Einstein equations with the invariant distribution, written as an update on an open set. Only existence for this map is claimed.

First shoot the same differential equations with amplitude one and central $\nu(0)=-1-d$, $d>0$, $m(0)=0$, allowing a constant lapse offset at infinity. At $\gamma=0$ this is the cubic energy polytrope with spatial exponent $9/2$ and $D=C_0(-1-\nu)_+^{9/2}$ for fixed $C_0>0$. By the scaling and existence in Theorem S the first edge $r_e$ is finite and simple. At that edge $\nu=-1$, and $m(r_e)/r_e=c_*d$ for a fixed $c_*>0$ by scaling. Thus $\nu_\infty=-1+c_*d$, with a transverse zero.

For small $\gamma$ the shooting function stays continuous uniformly for $d$ in a compact positive interval bracketing that zero. In detail, insert $m=4\pi\int_0^r t^2 D(\nu(t))dt$ into the central integral for $\nu$. Bounded $D,p$ and their bounded local derivatives from §2 give $m=O(r^3)$ and a Lipschitz bound $C r^3\|\delta\nu\|_\infty$ on differences. Thus the integrated equation on $[0,r_0]$ maps a closed unit neighborhood of the central constant into itself with Lipschitz bound $C r_0^2$ uniformly. Continue by ordinary continuous dependence up to a radius beyond the Newtonian edges. All denominators stay positive there by shrinking $\gamma$. The edge is now $\nu=\log(1-\gamma)/\gamma$ and remains transverse. Beyond it $\nu$ increases and the vacuum tail adds $-\log(1-2\gamma m_e/r_e)/(2\gamma)$ to the edge value. This is continuous through zero. Choose a zero of $\nu_\infty$ by the intermediate value theorem.

For this solution $L=m(\infty)>0$. Change $\nu(r)$ to $\nu(Lr)$ and $m(r)$ to $m(Lr)/L$. The equations then hold with amplitude $L^2$ and exterior mass one. To verify normalization independently, write $f_0=1-2\gamma m/r$. The isotropic kinetic pressure satisfies $p_\nu=-(D+\gamma p)$ by integration by parts in one velocity component (differentiate $F$ and use $\partial_{v_i}\mathcal E=e^{\gamma\nu}\gamma v_i/W$). Differentiating with the two spherical equations gives
$$\big(r^2 e^{\gamma\nu}\sqrt{f_0}\,\nu'\big)'=
4\pi A r^2 e^{\gamma\nu}(D+3\gamma p)/\sqrt{f_0}.$$
The primitive is zero at the center and tends to one at infinity. Hence $L^2$ equals precisely the trial normalization at the rescaled solution. The remaining angular equation follows from stress conservation (equivalently the radial contracted Bianchi identity) and regularity at the center. This constructs a spherical fixed point at the same prescribed physical cutoff and mass.
