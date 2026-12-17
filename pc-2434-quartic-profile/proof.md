# A quartic space-time resonance for gravity–capillary waves of finite depth

Denis Titov · Independent researcher · Partial result for [PC-2434](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2434)

## 1. What the estimate controls

Use the undisturbed depth as length unit and $\sqrt{h/g}$ as time unit. With tension per unit density $\sigma$, put
$$
 \beta=\frac{\sigma}{gh^2},\quad G(r)=r\tanh r,\qquad
 F(r)=(1+\beta r^2)G(r),\quad \omega(r)=\sqrt{F(r)}.
$$
There are two horizontal coordinates. Derivatives of $\omega$ always hold $\beta$ fixed. The object estimated here is the exact coefficient obtained by inserting the linear solution twice in the quadratic Duhamel term. It can be defined for all positive times independently of the lifespan of the full water wave solution.

**Theorem.** There is exactly one pair $x,\beta>0$ for which
$$
 \omega(2x)=2\omega(x),\qquad \omega''(x)=0.
 \tag{1}
$$
It satisfies $1.285234173341<x_*<1.285234173343$ and $0.19678637462<\beta_*<0.19678637463$. Write $R_*=2x_*$. At this point the two equal, parallel inputs give a quartic stationary point in the longitudinal direction and a quadratic one in the transverse direction. For slightly smaller $\beta$ two further ordered, unequal input pairs bifurcate locally at a common new output radius. They disappear for slightly larger $\beta$.

Fix $\beta_*$ and a unit vector $e$. Use a positive-branch Fourier profile $f$ smooth and supported in a sufficiently small ball about $x_*e$, with $f(x_*e)\ne0$. Use real surface data as in Section 2. Let $B_t$ denote the quadratic profile with a smooth output cutoff supported near $R_*e$ and equal to one on a smaller neighborhood. Then

* $B_t(R_*\theta)=4C(\theta)t^{1/4}+o(t^{1/4})$ with $C(e)\ne0$. The transition in radius has width $1/t$.
* For $0\le s<1/4$ the profile converges in $H^s(\mathbb R^2_\xi)$. Its $L^2$ tail has size comparable to $t^{-1/4}$. The limit has a nonzero one-sided power singularity on each side of the circle, belongs to $L^p$ exactly for $1\le p<4$ in the range $1\le p\le\infty$, and lies outside $H^{1/4}$.
* $\|B_t\|_{H^{1/4}}\asymp\sqrt{\log t}$ and $\|B_t\|_{H^s}\asymp t^{s-1/4}$ for $1/4<s\le1$ as $t\to\infty$.

Here $H^s_\xi$ measures spatial weights of the **profile** after undoing linear propagation. Ordinary physical Sobolev norms on this bounded frequency patch stay bounded for this term. Section 5 gives the two-parameter transition formula. Nothing here asserts blowup or global existence for the nonlinear evolution.

## 2. The actual interaction does not vanish

Write $\eta$ for elevation and $\psi$ for the potential trace. Symbols of radial operators below are evaluated at the length of the Fourier variable. The expansion through degree two is
$$
\begin{split}
 \eta_t &= G\psi-\nabla\cdot(\eta\nabla\psi)-G(\eta G\psi),\\
 \psi_t &=-(1+\beta|D|^2)\eta+
                  ((G\psi)^2-|\nabla\psi|^2)/2 .
\end{split}
\tag{2}
$$
Indeed the flat harmonic extension has multiplier $\cosh((z+1)r)/\cosh r$. The first trace correction has flat boundary value $-\eta G\psi$. Evaluating the normal velocity at the displaced surface adds $-\eta\Delta\psi-\nabla\eta\cdot\nabla\psi$. In Bernoulli's equation the time derivative of the moving trace adds $(G\psi)^2$ at this order, and graph curvature has no quadratic term.

Let $U=\eta+i(G/\omega)\psi$, so the linear profile is $e^{it\omega}\widehat U$. Take the inverse Fourier integral with measure $d\xi$ and exponential $e^{iX\cdot\xi}$. Specify $\widehat U(0)=f$, with the conjugate field carrying the reflected conjugate profile. Inversion gives real Schwartz data since the supports stay away from zero. Only the $++$ product reaches the output patch. Each positive input contributes multipliers $1/2$ and $-i\omega/(2G)$ to $\eta,\psi$. For inputs $p,q$ and $\xi=p+q$, the symmetric symbol $m$ is the symmetrization (average) of
$$
 -\frac i4(\xi\cdot q-G_\xi G_q)\frac{\omega_q}{G_q}
 -\frac i8\frac{G_\xi}{\omega_\xi}
 \frac{\omega_p\omega_q}{G_p G_q}(G_pG_q+p\cdot q),
$$
where subscripts mean evaluation at lengths. At $p=q=x\theta$ both imaginary parts are strictly negative, since $G_{2x}G_x<2x^2$. Thus with cutoff $\chi$ the quantity in the theorem is
$$
 B_t(\xi)=\int_0^t\!\int_{\mathbb R^2}e^{is\Phi}
 \chi(\xi)m(\xi-q,q)f(\xi-q)f(q)\,dq\,ds,\qquad
 \Phi=\omega_\xi-\omega_{\xi-q}-\omega_q .
 \tag{3}
$$
This normalization uses the coefficient of the square of the data parameter, without a factorial multiplier.

## 3. A single critical tension

Put $y=\tanh x$. By the double-angle identity, the sign of $F(2x)-4F(x)$ is the sign of $\beta-W(x)$, with strictly positive smooth factor at each $x>0$, where
$$
 W(x)=\frac{y^2}{x^2(3-y^2)} .
$$
This decreases strictly, with negative derivative, from $1/3$ to zero. Logarithmic differentiation reduces the derivative test to $3(x\coth x-1)<2\sinh^2 x$. In fact $3(x\coth x-1)<x^2$ by the series of $(3+x^2)\sinh x-3x\cosh x$, whose coefficients at degrees $2m+1$ have numerators $4m(m-1)$ over $(2m+1)!$ for $m\ge1$. It follows also that
$$
 \mu_\beta(R)=\omega(R)-2\omega(R/2),\qquad
 \mu_\beta'(2x)>0\quad\text{at }\beta=W(x).
$$

Substitute $\beta=W(x)$ **after** differentiating $F$. The sign of curvature is the sign of
$$
 H=(3-y^2)^2(2FF''-(F')^2)
 =-9y^2+24y^4-4y^6+6xy(1-y^2)(3+2y^2)-9x^2(1-y^2)(1+3y^2).
$$
The double-angle formulas give
$$
\begin{split}
 32\cosh^6(x)H={}&11\cosh(6x)-42\cosh(4x)-75\cosh(2x)+106\\
 &+48x\sinh(2x)+120x\sinh(4x)-144x^2(\cosh(4x)+\cosh(2x)).
\end{split}
$$
The constant cancels. For $m\ge1$ the coefficient at $x^{2m}$ is $4^m C_m/(2m)!$, where
$$
 C_m=11\cdot9^m-4^m P(m)-Q(m),\quad
 P(m)=36m^2-78m+42,\quad Q(m)=144m^2-120m+75 .
$$
The first five values are $0,0,-1440,-8064,81216$. For $m\ge5$, $9P(m)>4P(m+1)$ and $9Q(m)>Q(m+1)$ by expanding in $m-5$. Hence $C_m>0$ from five onwards. Dividing the series by $x^8$ gives a function with positive derivative ranging from $-\infty$ to $+\infty$. The unique root is simple.

The [rational certificate](check.py) evaluates $F$ and $\omega$ by Taylor coefficients to order four at variable $x$ with frozen parameter. It encloses $\tanh x$ using the exponential series through degree 64 and bounds the remaining terms by the first omitted term times $1/(1-2x/66)$, also at the doubled argument with that argument substituted. Square roots use integer bracketing. Signs at the stated endpoints give the bracket, and interval evaluation there gives
$$
 0.25<\omega'''(x_*)<0.26,\quad -0.121<\omega''''(x_*)<-0.119,
 \quad 0.143<a:=\mu_{\beta_*}'(R_*)<0.144 .
$$
The [Lean file](Algebra.lean) checks the curve identity, the polynomial curvature reduction and the coefficient sign induction.

## 4. Splitting of the resonant pairs

For nearby tensions put $x=x(\beta)=W^{-1}(\beta)$, $R=2x+\delta$, $\xi=R\theta$ and $q=\xi/2+u\theta+v\theta^\perp$. The phase is even separately in $u,v$. Change $v$ to
$$
 w=v\sqrt{(\Phi(u,0)-\Phi(u,v))/v^2}.
$$
The quotient extends smoothly and is positive near the central point since its value there is $\omega'(x_*)/x_*>0$. Thus
$$
 \Phi=\phi(u)-w^2,\qquad
 \phi=\mu_\beta(R)+p(\beta,R)u^2+c(\beta,R,u^2)u^4,
 \quad p=-\omega''(R/2),\quad c_*=-\omega''''(x_*)/12>0 .
 \tag{4}
$$
All local phase functions are analytic. Shrink the patch so $\partial_u^4\phi$ is uniformly positive. Write $p_0(\beta)=p(\beta,2x(\beta))$. Section 3 gives $p_0'(\beta_*)>0$.

Space-time resonance requires $\Phi=0$ and stationarity in $q$ at fixed output. Hence $w=0$. At $u=0$ only $\delta=0$ works locally. For $u\ne0$ solve $\phi=0$ and $\partial_{u^2}\phi=0$ in $(\delta,u^2)$. The triangular Jacobian at the central point has diagonal $a,2c_*$. The implicit function theorem gives
$$
 u^2=-p_0/(2c_*)+O(p_0^2),\qquad
 \delta=p_0^2/(4c_*a)+O(|p_0|^3).
$$
Only $\beta<\beta_*$ gives positive $u^2$ locally. The two signs exchange inputs. This classifies the local branches, with no assertion about remote interactions.

## 5. The transition profile

Denote the smooth amplitude of (3) after the change of variables (including the Jacobian) by $A$. At the central point its value is
$$
 A_*(\theta)=\sqrt{x_*/\omega'(x_*)}\,
   \chi(R_*\theta)m(x_*\theta,x_*\theta)f(x_*\theta)^2 .
$$
Keep the data and cutoff fixed as $\beta$ varies. Let $\sqrt t\,p_0(\beta)\to\lambda$ and $t\delta\to d$ with $\beta\to\beta_*$. Then
$$
 t^{-1/4} B_t(R\theta)\ \longrightarrow\
 \sqrt\pi e^{-i\pi/4} A_*(\theta)
 \int_0^1 y^{-3/4}e^{iady}
 \left(\int_\mathbb R e^{i(c_*z^4+\lambda\sqrt y\,z^2)}dz\right)dy .
 \tag{5}
$$
The inner integral is oscillatory. Convergence holds locally uniformly in the scaled parameters (equivalently use their current bounded values in the right side with an $o(1)$ error) and uniformly in the angular patch.

Here are details. For $s\ge1$ integration in $w$ yields
$$
 \sqrt\pi e^{-i\pi/4}s^{-1/2}A(u,0)+O(s^{-3/2})
$$
after removing $e^{is\phi}$. The expansion is uniform by Fourier inversion in $w$ and $|e^{i\rho^2/(4s)}-1|\le \rho^2/(4s)$ against the rapidly decreasing transformed amplitude. The fourth derivative test in $u$ gives a further $O(s^{-1/4})$ for the integral of the leading amplitude. We use the one-dimensional van der Corput bound with the supremum plus total variation of the amplitude. Thus the integrand in time is bounded by $C(1+s)^{-3/4}$, uniformly even at branch merger.

Set $s=ty$ and $u=s^{-1/4}z$. For fixed positive $y$ the phase $s\phi$ on bounded $z$ tends to $ady+\lambda\sqrt y\,z^2+c_*z^4$ since $p-p_0=O(\delta)$. On $|z|\ge M$ within the patch, for $M$ sufficiently large depending only on a bound for the parameters, its derivative in $z$ has absolute value at least $c|z|^3$ and its second derivative is $O(z^2)$. Integration by parts bounds the tails by $O(M^{-3})$, uniformly using the variation of the rescaled amplitude. The time majorant in the scaled integral is $Cy^{-3/4}$. Dominated convergence gives (5).

For $\beta=\beta_*$ the prefactor multiplying $\int_0^1 y^{-3/4}e^{iady}dy$ is
$$
 C(\theta)=\sqrt\pi e^{-i\pi/4} A_*(\theta)
          \frac{\Gamma(1/4)e^{i\pi/8}}{2c_*^{1/4}} .
$$
The quartic integral follows by $v=c_*z^4$ on the positive half-line and Abel damping. This coefficient is bounded away from zero on a smaller angular interval. With fixed nearby $\beta\ne\beta_*$ the equal-input point is nondegenerate. A cutoff isolating that point at its resonant output gives a logarithmic term by ordinary two-dimensional stationary phase ($s^{-1}$ with nonzero coefficient, $O(s^{-2})$ error).

## 6. Bounds across the circle

Fix the critical parameter for the rest of the proof. For $T\ge1$, $1\le b\le2$ put $D_T=B_{bT}-B_T$. For $j=0,1$ and $\delta=|\xi|-R_*$ we claim
$$
 |\nabla_\xi^jD_T|\ \lesssim\
 T^{1/4+j}(1+T|\delta|)^{-3/4}.
 \tag{6}
$$
Work in the fixed coordinates $u,w$ of (4), differentiating after substitution. Each new integrand has a smooth uniformly supported amplitude with a factor $s^\ell$, $0\le\ell\le j$. The preceding time majorant proves (6) for $T|\delta|\le1$. Else set $r=|\delta|$ with $r\le1$. The integrated error in the $w$ expansion is $O(T^{\ell-1/2})$, sufficient for (6).

For the leading term split in $u$ by a smooth cutoff on $|u|\le2\varepsilon r^{1/4}$ equal to one up to $\varepsilon r^{1/4}$. In this inner integral $|\phi|\gtrsim r$, since $|\mu|\gtrsim r$, $p=O(r)$ and $\varepsilon$ is fixed small. Dividing the cutoff amplitude by $\phi$ costs $O(r^{-1})$ in supremum plus variation. This follows from $\int_{\rm inner}|\phi'|\,du=O(r)$ and bounded variation of the cutoff. Integrate once in $s$ and apply the fourth derivative test in $u$ to the boundary terms and to the integral with differentiated $s^{\ell-1/2}$. The result is $O(T^{\ell-3/4}r^{-1})$.

On the outer part $|\phi'|\gtrsim |u|^3$ and $|\phi''|\lesssim u^2$ after shrinking the patch. Indeed $r/u^2\le\sqrt r/\varepsilon^2$. One integration by parts in $u$ gives $O(s^{-1}r^{-3/4})$ before multiplying by $s^{\ell-1/2}$, since $\int_{\varepsilon r^{1/4}}^\infty u^{-4}du=O(r^{-3/4})$. The time integral is $O(T^{\ell-1/2}r^{-3/4})$, which also dominates the inner estimate when $Tr>1$. This proves (6).

Consequently the limit exists pointwise away from the circle and
$$
 |B_\infty-B_T|\lesssim T^{-1/2} r^{-3/4}\quad (Tr\ge1),\qquad
 \|D_T\|_{H^s}\lesssim T^{s-1/4}\quad(0\le s\le1).
 \tag{7}
$$
For the second bound integrate the square of (6) in radius using $\int(1+T|\delta|)^{-3/2}d\delta=O(T^{-1})$ and interpolate. Summing on doubling time intervals proves the asserted convergence below the threshold and the corresponding upper bounds away from the endpoint. At $s=1/4$, for blocks with $T\le S$, Cauchy–Schwarz gives
$$
 |\langle D_T,D_S\rangle_{H^{1/4}}|
 \le \|D_T\|_{H^{1/2}}\|D_S\|_2\lesssim (T/S)^{1/4}.
$$
Summation gives the upper bound $O(\sqrt{\log t})$, including a final incomplete block and the bounded initial interval.

## 7. Sharpness

Apply (5) at $t=L/r$ for fixed $L\ge1$, then (7) to pass to infinite time with error at most $O(L^{-1/2})$ after multiplication by $r^{1/4}$. Sending $L\to\infty$ gives uniformly in the angular patch
$$
 r^{1/4}B_\infty((R_*\pm r)\theta)
 \longrightarrow C(\theta)\Gamma(1/4)a^{-1/4}e^{\pm i\pi/8}.
 \tag{8}
$$
Here $\int_0^\infty z^{-3/4} e^{\pm iaz}dz$ converges at infinity by parts. This proves the claimed $L^p$ test. On a smaller arc the right side is bounded away from zero. There $|B_t|\lesssim t^{1/4}$ for $t\ge1$, whereas $|B_\infty|\gtrsim r^{-1/4}$. Integrating the square of the difference over $0<r<c_0/t$ for small $c_0$ gives the matching $L^2$ lower bound.

For $0<s<1$ the squared $H^s$ norm controls the integral in angle of the one-dimensional radial fractional seminorm squared on a smaller patch. This follows by a smooth localization, the bi-Lipschitz polar chart in the difference norm and $|\rho_{\rm radial}|^{2s}\le|\rho|^{2s}$ in chart Fourier coordinates. At $s=1$ use the radial derivative. Take the positive side of the circle, $L/t\le r\le r_0$, $2r\le r'\le3r$. By (7)–(8), for large fixed $L$ and small fixed $r_0$,
$$
 |B_t((R_*+r)\theta)-B_t((R_*+r')\theta)|\gtrsim r^{-1/4}.
$$
Indeed the leading coefficients coincide and $1-2^{-1/4}>0$. The errors relative to $r^{-1/4}$ can be made uniformly smaller than half this gap times the minimum coefficient modulus. Thus the squared seminorm dominates a constant times $\int_{L/t}^{r_0} r^{-1/2-2s}dr$. The same argument for the limit goes down to $r=0$. This proves the endpoint and the lower estimates through $s<1$. For $s=1$ compare $r=L/t$ and $2r$, using Cauchy–Schwarz on the interval for the derivative. Its squared integral dominates a constant times $r^{-3/2}$. This completes the proof.

### Consequence for perturbative approaches

Any time-uniform second-order expansion on these data into localized profile $H^{1/4}_\xi$ with a uniformly bounded quadratic coefficient would contradict the endpoint estimate. For example this applies to a family of uniformly bounded second derivatives at zero if differentiating the equations twice at each finite time gives twice (3). No differentiation at infinite time is assumed. A theory allowing growth of weights, a weaker topology, or a nonlinear modification of the profile is outside this obstruction.
