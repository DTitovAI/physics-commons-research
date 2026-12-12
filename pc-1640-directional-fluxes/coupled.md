# Unequal diffusivities, transfer in both fields and a sector spectrum

PC‑1640 · Extension and main result · 12 December 2026

The [one-way example](proof.md) gives an exact finite-viscosity formula in a scalar reduction. Here we drive **both** Elsasser fields. The viscosity and magnetic diffusivity can be different with an arbitrary fixed positive finite ratio. Cross diffusion then acts in both directions even on the small scales. The forcing law stays fixed as the two diffusivities go to zero.

## 1. Statement

Let $s\in\{+1,-1\}$. Use velocity viscosity $\nu(1+\lambda)$ and magnetic diffusivity $\nu(1-\lambda)$, $|\lambda|<1$. Write $B=|B|(0,\beta,\sqrt{1-\beta^2})$, $0<\beta<1$, $b=B_y>0$. Coordinates may be rotated about the guide field as in the first paper. In these coordinates the two Elsasser equations are
$$
 (\partial_t-sb\partial_y)z_s+z_{-s}\cdot\nabla z_s
   =-\nabla p+\nu\Delta(z_s+\lambda z_{-s})+f_s
$$
on profiles independent of $z$. Let $Y_s=y+sb t+\gamma_s$ for independent uniform phases. Use independent complex circular Brownian motions of unit variance rate. Fix all $F_s,\sigma_s>0$. The forcing is
$$
 f_s\,dt=F_s\cos(Y_{-s})e_1\,dt
 +\sigma_s e_3\operatorname{Re}(e^{ix}dW_s(t)).
$$
Every forced wave number has length one. Let $I_s=\sigma_s^2/8$, $d_\parallel=\beta$, $d_\perp=\sqrt{1-\beta^2}$, and put
$$
 A_s=\frac{F_s}{\sqrt{4b^2+\nu^2(1-\lambda^2)^2}},\qquad
 \ell_s=(A_{-s}/\nu)^{1/3},\qquad \omega_s=\nu\ell_s^2.
$$

For an exact stationary homogeneous family constructed below, the two **total** directional nonlinear fluxes satisfy
$$
 \sup_{K\ge1}\left|\Pi_i(K)-\sum_s I_s H(K/(d_i\ell_s))\right|
 \le C\sum_s I_s\ell_s^{-1/3},\qquad
 H(x)=\frac1{2\pi}\int_0^{2\pi}
       \exp\big(-2x^3/(3|\cos y|)\big)\,dy .
 \tag{9}
$$
This is an absolute, asymptotic bound. At fixed forcing and field on compact interior parameter sets it is $O(\nu^{1/9})$. The constant need not be small. No claim of optimality of this exponent is made. The [quantitative comparison](profile.md) is part of the proof.

The joint spectrum has an exact covariance representation at every $\nu>0$. Its scaled limit away from the origin is given in §5, including an explicitly two-dimensional sector spectrum after a distribution of forcing orientations. These statements are restricted to the family, with no claim of attraction of arbitrary initial states.

## 2. Realizing the forcing without adjusting it as viscosity changes

Write $D_s=\partial_t-sb\partial_y$, and let
$$
 Z_s(v)=A_s\sin(v+\delta_s),\qquad
 (\cos\delta_s,\sin\delta_s)=
 \frac{(-2sb,\nu(1-\lambda^2))}
      {\sqrt{4b^2+\nu^2(1-\lambda^2)^2}}.
$$
Set
$$
 z_s=U_s e_1+e_3\operatorname{Re}(e^{ix}w_s),\qquad
 U_s=Z_s(Y_{-s})-\lambda Z_{-s}(Y_s).
$$
Indeed $D_sY_s=0$, $D_sY_{-s}=-2sb$ and $U_s+\lambda U_{-s}=(1-\lambda^2)Z_s(Y_{-s})$. Thus the horizontal equations hold with the fixed forcing. The only nonlinear term is the horizontal advection of the vertical component, with zero divergence. Pressure can be constant. The vertical equation is
$$
 (D_s+iU_{-s})w_s=\nu(\partial_y^2-1)(w_s+\lambda w_{-s})+\sigma_s\dot W_s .
 \tag{10}
$$
Both advections and both cross diffusion terms are present when $\lambda\ne0$. The vertical modes do not feed back into the horizontal shear. This triangular structure remains important.

Use the Hermitian matrix $M$ with diagonal 1 and off-diagonal $\lambda$ on the two components. For the homogeneous vertical evolution $w$ the probability-volume norm satisfies
$$
 \frac{d}{dt}\|w\|_2^2=-2\nu\sum_n(1+n^2)\,w_n^* M w_n .
 \tag{11}
$$
This gives contraction at least $e^{-\nu(1-|\lambda|)t}$ over duration $t$. For fixed phases the deterministic equation has a unique evolution, for example by the diagonal-in-frequency heat and translation evolution with generator $sb\partial_y+\nu M(\partial_y^2-1)$ and a bounded skew multiplication perturbation. The energy estimate is preserved in Fourier projections. The stochastic convolution from $-\infty$ therefore exists and solves (10). The random phases rotate by fixed angles under shifts of time or $y$. Circular noise handles $x$ shifts. Hence the joint law is stationary and homogeneous.

Let $w^{(s)}(\tau;t_0)$ be the deterministic solution of (10) after an impulse with constant unit amplitude in component $s$ and zero in the opposite component at $t_0$. Let the bar on scalar expressions denote phase average. The sums below use that this average removes dependence on the absolute starting time. Vertical total energy at the conjugate pair $\pm(1,n,0)$ and total dissipation there are exactly
$$
 E_n=\sum_s I_s\int_0^\infty\overline{|w^{(s)}_n|^2}\,d\tau,\quad
 D_n=\sum_s 2\nu I_s(1+n^2)\int_0^\infty
    \overline{(w^{(s)}_n)^* M w^{(s)}_n}\,d\tau .
 \tag{12}
$$
This is Itô isometry with conditioning on the phases. To include the horizontal atom add $(1+\lambda^2)(A_+^2+A_-^2)/8$ at $(d_\perp,d_\parallel)$, by the independent phase average. Its stationary input and dissipation balance separately. Its nonlinear flux is zero. For $K\ge1$ both noise inputs are inside the cutoff. Consequently $\Pi_i(K)=\sum_{k_i(n)>K}D_n$, with
$$
 k_\parallel(n)=\beta|n|,\qquad
 k_\perp(n)=\sqrt{1+(1-\beta^2)n^2}.
$$
Each impulse contributes total dissipation $I_s$ by (11). No sign is assumed for transfer at an individual edge in frequency space.

## 3. Removing the rapid phase and the opposite-field defect

Fix one impulse sign $s$, starting time $t_0$, and write $\ell=\ell_s$, $A=A_{-s}$, $\omega=A/\ell$, $r=\omega(t-t_0)$, $y_*=Y_s+\delta_{-s}$. All constants below can be chosen uniformly in the phases and in $t_0$. A periodic real function $\psi$ exists with
$$
 -2sb\psi'=\lambda Z_s
$$
since $Z_s$ has mean zero. Put
$$
 g(t,y)=\exp\{i[\psi(Y_{-s}(t,y))-
             \psi(Y_{-s}(t_0,y+sb(t-t_0)))]\}.
$$
This has modulus one, starts at one, and $D_s g=i\lambda Z_s(Y_{-s})g$. Its spatial derivatives through any fixed order are bounded uniformly. Thus the oscillating part $-\lambda Z_s(Y_{-s})$ in $U_{-s}$ is canceled by the phase. The approximation in the receiving field is
$$
 w^0=g\,a_r(y_*)e^{-i\ell r\sin y_*},
 \qquad a_r(y)=e^{-r^3\cos^2 y/3}.
$$
In the opposite component use
$$
 w^1=\lambda\nu(2sb)^{-1}\partial_y w^0.
 \tag{13}
$$
The two-component trial vector starts at the exact impulse because $\partial_y w^0(t_0)=0$. Omitting (13) would leave a leading residual from cross diffusion. The cancellation follows directly from $D_{-s}=D_s+2sb\partial_y$.

Here are estimates including all residual terms. For $r\ge1$,
$$
 \|a_r\|_2\le C r^{-3/4},\quad
 \|\partial_y^j a_r\|_2\le C_j r^{3j/2-3/4}\quad(j=1,2).
 \tag{14}
$$
Use the bounded density of $\cos y$ near zero and exponential suppression elsewhere, or split at $|\cos y|=1/2$. Each spatial derivative of the Gaussian costs at most $Cr^{3/2}$ upon weakening its exponent by a fixed factor. For $r\le1$ all these norms are bounded.

Take $1\le R\le\ell^{2/9}$. In the $s$ equation the residual of $w^0$ without $w^1$, divided by $\omega$, has norm bounded by
$$
 C\left[\frac{r}{\ell}(\|a_r\|_2+\|a'_r\|_2)
 +\frac{1}{\ell^2}(\|a_r\|_2+\|a'_r\|_2+\|a''_r\|_2)\right].
$$
Indeed the $r^2\cos^2$ term cancels exactly as in the one-way calculation. The derivatives of $g$ only add the displayed lower orders. Its integral in $r$ to $R$ is at most $C(R^{11/4}/\ell+R^{13/4}/\ell^2)$.

For the other residuals one can use cruder bounds $\|\partial_y^j w^0\|_2\le C_j[\ell(1+r)]^j$ for $j=0,1,2,3$ in this range. These follow by differentiating the phase and envelope, since $(1+r)^{3/2}\lesssim\ell(1+r)$. Also $\|\partial_y D_s w^0\|_2\le C\ell(1+r)$ by differentiating
$$
 D_s w^0=(i\lambda Z_s(Y_{-s})-iA\sin y_*-\omega r^2\cos^2 y_*) w^0 .
$$
The physical residual in the opposite field equals
$$
 \frac{\lambda\nu}{2sb}
 (\partial_y D_s w^0+iU_s\partial_y w^0)
 +\lambda\nu w^0-\nu(\partial_y^2-1)w^1 .
$$
The remaining $s$ residual is $-\lambda\nu(\partial_y^2-1)w^1$. Since $\nu=A/\ell^3$, their physical time integrals of norms total at most $C(R^2/\ell+R^4/\ell^2)$. Consequently the full trial residual in $L^1_tL^2_y$ is bounded by
$$
 \mathcal E_R=C(R^{11/4}/\ell+R^4/\ell^2).
 \tag{15}
$$

## 4. From evolution errors to complete spectra

By (11) the norm error through $R/\omega$ is at most $\mathcal E_R$. The square root of the integrated dissipation of the error is also at most $\mathcal E_R$, by integrating the norm bound on the residual up to each time and then the energy inequality. Thus on every set of modes the error in the normalized dissipative mass is at most $(2+\mathcal E_R)\mathcal E_R$ by Cauchy–Schwarz. The omitted mass at later ages is exactly the norm squared still present at $R/\omega$. By (13)–(15) it is at most
$$
 C(R^{-3/2}+\ell^{-4}(1+R)^2+\mathcal E_R^2).
$$
This is why a finite-age approximation gives a prediction for a stationary spectrum with arbitrarily old contributions.

In the integrated dissipation norm of the trial, keep only the phase derivative of $w^0$ in the $s$ component. The retained amplitude, using time $dr$ and omitting a constant of modulus one, is
$$
 f_r(y)=\sqrt2\,r\cos y_*\,g(t,y)\,a_r(y_*)e^{-i\ell r\sin y_*}.
 \tag{16}
$$
The diagonal of $M$ is one, so its masses are the scalar squared Fourier coefficients. The discarded undifferentiated part and the derivative of $ga_r$ have norm at most $C R^{5/4}/\ell$ in $L^2(dr\,dy)$ after including the factors $\sqrt2/\ell$, by (14). The opposite component and its derivative cost at most $C R^{5/2}/\ell^2$ using (13). All these costs are bounded by (15). The retained amplitude has integrated squared norm at most one by the exact derivative in $r$ of $\|a_r\|_2^2$. Thus the total error on any frequency set is $O(\mathcal E_R+R^{-3/2})$.

By [the frequency comparison](profile.md), the masses of (16) give the claimed two fluxes with uniform error $O(\ell^{-1/3})$ at $R=\ell^{2/9}$. At this $R$ the first term in (15) is $O(\ell^{-7/18})$, smaller than the tail budget. The comparison applies separately to each starting phase and each sign. Summing gives (9). The two fluxes count some of the same transfers.

## 5. A joint density on an angular sector

Write $L_s(\beta)=(F_{-s}/(2b))^{1/3}$ and $d=(d_\perp,d_\parallel)$. For bounded continuous tests $\varphi$ of compact support away from the origin, the joint energy at scaled wave numbers has limit
$$
 \lim_{\nu\to0}\nu^{1/3}\sum_n E_n
  \varphi(\nu^{1/3} k_\perp(n),\nu^{1/3}k_\parallel(n))
 =\sum_s \frac{I_s}{2L_s^2}
    \int \frac{\varphi(L_s d|\xi|)}{\xi^2}\,dP,
 \tag{17}
$$
with $P$ the probability in (5) of [the scalar note](proof.md). To justify using the energy instead of the dissipation matrix, replace $M$ by the identity in the weighted mass. It is bounded above by $M/(1-|\lambda|)$ as a quadratic form. Thus both the tail control and error-norm convergence remain valid. The leading term occupies only the receiving component, whose diagonal weight is one. Divide this new mass by $2\nu^{2/3}(1+n^2)$, which is bounded away from zero on the support, and use $\nu^{1/3}\ell_s\to L_s$. The horizontal atom does not contribute.

Now fix the guide vector in the laboratory, choose $\beta$ with continuous density $p$ in a compact subinterval of $(0,1)$ and choose the frame uniformly around the guide axis, once per realization. This is a prescribed forcing distribution on the lifted whole space. Its conditional predictions are (9) and (17), and constants are uniform on the orientation interval. Average them for the ensemble. With $u=k_\perp^{\rm scaled}$, $v=|k_\parallel^{\rm scaled}|$, $r_*=\sqrt{u^2+v^2}$, $\beta=v/r_*$, the limiting energy density relative to $du\,dv$ on $r_*>0$ is
$$
 \boxed{\displaystyle
 p(\beta)\frac{\sqrt{1-\beta^2}}{r_*}
 \sum_s\frac{I_s}{2 L_s r_*^2}\,
 h_*(r_*/L_s),\qquad h_*(x)=-H'(x).
 }
$$
Indeed $|\xi|$ has tail $H$, the radial variable is $r_*=L_s|\xi|$, the energy multiplier is $1/(2r_*^2)$, and the Jacobian from $(r_*,\beta)$ is $r_*/\sqrt{1-\beta^2}$. This gives a density on a sector, not just a single ray. It comes from an ensemble of orientations. No individual realization is asserted to have angular mixing. The force, rather than selection of a turbulent attractor, specifies the frame distribution.

## 6. Limits of the result

Uniformity excludes the endpoints $\beta=0,1$, vanishing shear forcing and $|\lambda|=1$. Both shear advections are present and the waves communicate by cross diffusion, but the transverse geometry still suppresses nonlinear feedback onto the shear. The total flux is predicted for the stationary solution constructed with these data. Individual kinetic and magnetic fluxes, stability to unrelated three-dimensional perturbations, and universal spectra of developed MHD turbulence are outside this result.
