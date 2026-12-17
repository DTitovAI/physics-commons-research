# A single odd power can beat the free-diffusion precision bound

Denis Titov · Independent researcher · PC-6890

## Result and order of limits

Use mass and thermal energy one. On the circle of circumference $2\pi$ take

$$
dx=v\,dt,\qquad dv=(-U'(x)-\gamma v+f)\,dt+\sqrt{2\gamma}\,dW.
$$

Start in the stationary law $\pi_f$. Write $I_T(g)=\int_0^T g(x_s,v_s)\,ds$, $j_g=\pi_f g$, and
$D_f(g,h)=\lim_{T\to\infty}\operatorname{Cov}_f(I_T(g),I_T(h))/(2T)$.
Use $D_f(g)=D_f(g,g)$ and

$$
R(f,\gamma;g)=\frac{f j_v D_f(g)}{j_g^2}.
$$

**Theorem.** The universal lower bound by the weak-drive free value $c_n$ for $g=a(x)v^n$ is false.

* With $U=\cos x$, $\gamma=10^{-3}$ and $g=-\cos(x)v^3$, the limit of $R$ as $f\to0$ is less than $1.012$. The free value is $11/9$. Sections 1–3 give a short proof at this fixed positive friction.
* Even **$a=1$** works. For $g=v^3$ and $U=2\cos x$ the iterated limit $\lim_{\gamma\downarrow0}\lim_{f\to0} R$ is strictly below $10/9$. For each $k\ge2$, $g=v^{2k+1}$ and $U=6k\cos x$ the same limit is at most $3/2<c_{2k+1}$. For every fixed $k\ge1$ the iterated limit for $U=B\cos x$ tends to one as $B\to\infty$.

In the second assertion choose a sufficiently small **positive** friction first and then a sufficiently small **positive** drive depending on that friction. The strict inequalities with the free values hold at such finite parameters, with nonzero mean currents. No uniformity in friction of the response expansion is used. The result leaves the conventional bound with right side one, in particular the displacement question $n=1$, undecided.

## 1. From equilibrium covariance to a driven example

Put $H=v^2/2+U(x)$ and

$$
L_f=A+\gamma S+f\partial_v,\qquad A=v\partial_x-U'\partial_v,\qquad S=\partial_v^2-v\partial_v .
$$

At $f=0$ the probability measure is $\mu=Z^{-1}e^{-H}\,dx\,dv$, with $dx$ normalized to mass one on the circle. The equilibrium adjoint is $-A+\gamma S$. Below $D=D_0$ and angle brackets are the real $L^2(\mu)$ pairing. For smooth observables of polynomial growth odd in $v$, at fixed $\gamma>0$,

$$
j'_g(0)=D(g,v),\qquad D_f(g)\longrightarrow D(g).
\tag{1}
$$

Here and below the derivative is with respect to the force. We give details because using equilibrium at zero mean without this step would not produce a counterexample.

### Mixing and continuity at fixed friction

For $|f|\le1$ the one-step transition $P_1^f$ satisfies a common geometric drift and small-set minorization for every weight $w_p=1+|v|^{2p}$, $p\ge1$ integral. Indeed the explicit variation of constants formula has first term $e^{-\gamma}v$, a bounded drift integral and a Gaussian convolution of the Brownian increments. Taking moments gives $P_1^f w_p\le \rho w_p+C_p$ with any $\rho$ strictly between $e^{-2p\gamma}$ and one. Moments for times in $[0,1]$ are bounded by a constant times the same weight.

For minorization lift the initial and final positions to $[0,2\pi]$, and restrict velocities at both ends to bounded intervals. For the free reference process ($U=f=0$) the joint endpoint of integrated velocity and velocity is a nonsingular Gaussian since the two integration kernels are linearly independent. Its density has a positive lower bound on these compacts. For $b=f-U'$ the log likelihood on the free path is

$$
\frac{ b(x_1)v_1-b(x_0)v_0-\int_0^1 b'(x_s)v_s^2 ds+
\gamma\int_0^1 b(x_s)v_s ds}{2\gamma}
-\frac{1}{4\gamma}\int_0^1 b(x_s)^2ds .
$$

This is Girsanov's formula integrated by parts, valid since $b$ is bounded and $x$ has finite variation. On conditioning the free process on these endpoints the expected log likelihood is bounded below uniformly. The conditional velocity means and variances are bounded on this set by Gaussian regression, uniformly over $0\le s\le1$. Jensen's inequality supplies the desired density lower bound. Projecting this one lift onto the circle suffices.

The weighted Harris theorem [Hairer and Mattingly, Theorem 1.2](https://arxiv.org/abs/0810.2777) now gives a unique stationary law with all polynomial moments and exponential convergence of $P_s^f-\pi_f$ in the weighted supremum norm $\|h\|_p=\sup |h|/w_p$, uniformly for $|f|\le1$. Apply it on a sufficiently large drift sublevel and use the short-time bound for fractional times. Uniqueness at time one implies invariance at every time. All constants here may depend on $\gamma$.

Relative to the zero-force process, the likelihood up to fixed time $s$ is
$\exp(fW_s/\sqrt{2\gamma}-f^2s/(4\gamma))$.
Its first-order expansion in $L^2$ and Cauchy–Schwarz with the $2p$ weight give operator-norm differentiability of $P_s^f$ at zero on each such space, uniformly on bounded time intervals. For $h$ centered under $\mu$ let $G h=\sum_{j\ge0}P_j^0 h$. Then

$$
(\pi_f-\mu)h=\pi_f(P_1^f-P_1^0)G h .
$$

The uniform moment bound first gives convergence in the weighted dual norm at rate $O(|f|)$, then differentiability by dividing by $f$. This applies to arbitrary $h$ after centering. Thus stationary covariances are continuous at each lag, by using a larger weight for a product. They decay exponentially with a common integrable envelope by the same mixing estimate. Integrating the two time directions with factor $1/2$ proves existence and continuity of $D_f$ by the stationary covariance formula.

### Force derivative

Differentiate $\pi_f P_s^f g=\pi_f g$ at zero. For fixed $T$, the derivative of $T^{-1}\mathbb E_{\mu,f}I_T(g)$ with initial law held at $\mu$ equals

$$
\pi'_0 g - \frac{1}{T}\int_0^T\pi'_0 P_s^0 g\,ds .
$$

The second term tends to zero by mixing. On the other hand the likelihood derivative gives this same derivative as the equilibrium expectation of $I_T(g)/T$ times

$$
\frac{v_T-v_0+\int_0^T U'(x_s)ds+\gamma I_T(v)}{2\gamma}.
$$

Equilibrium is invariant under time reversal with velocity flip, since the flip conjugates $L_0$ to its adjoint. The endpoint difference and potential term are even under this reversal, whereas $I_T(g)$ is odd. Only $\mathbb E_\mu[I_T(g)I_T(v)]/(2T)$ survives. This proves (1). In particular, if $D(g,v)>0$, for all sufficiently small positive $f$ the current is positive and

$$
\lim_{f\to0}R(f,\gamma;g)=\frac{D(v)D(g)}{D(g,v)^2}.
\tag{2}
$$

For the free potential and $a=1$, expand $v^{2k+1}=\sum b_m {\rm He}_m(v)$ in probabilists' Hermite polynomials. The equilibrium velocity is an Ornstein–Uhlenbeck process, with each mode decaying at rate $m\gamma$ and squared norm $m!$. Hence

$$
c_{2k+1}=\sum_{m\ {\rm odd}}\frac{b_m^2m!}{m b_1^2}\ge 1+2k^2/9 .
\tag{3}
$$

Indeed $b_1=\mathbb E v^{2k+2}$ and $b_3/b_1=k/3$ by Gaussian moments. For $k=1$ there are no higher terms.

## 2. Two equilibrium estimates

Write $\|h\|_D=\sqrt{D(h)}$, a seminorm. For smooth real periodic $F$ with polynomial bounds on its derivatives, the forward and stationary backward Dynkin martingales on $[0,T]$ are

$$
M^+=F_T-F_0-I_T(AF+\gamma SF),\qquad
M^-=F_0-F_T-I_T(-AF+\gamma SF).
$$

The backward process here is the ordinary time reversal without flipping velocity. Both second moments equal $2\gamma T\|F_v\|_2^2$ by the carré du champ. Localization is justified by the Gaussian moments. Adding and subtracting the two relations, using the triangle inequality and discarding the endpoint term after division by $\sqrt{2T}$, gives

$$
\|\gamma SF\|_D,\quad \|AF\|_D\ \le\ \sqrt{\gamma}\,\|F_v\|_2 .
\tag{4}
$$

For an odd $C^2$ invariant $\psi$ with $A\psi=0$ and the same growth bounds, $L_0\psi=L_0^*\psi=\gamma S\psi$. Integrating
$-\partial_s\langle g,P_s^0\psi\rangle$ and the corresponding adjoint expression from zero to infinity gives $D(g,-\gamma S\psi)=\langle g,\psi\rangle$ for centered $g$. The boundary at infinity vanishes by mixing. Taking $g=-\gamma S\psi$ also gives $D(-\gamma S\psi)=\gamma\|\psi_v\|_2^2$. Cauchy–Schwarz in the covariance seminorm yields

$$
\gamma D(g)\ge \frac{\langle g,\psi\rangle^2}{\|\psi_v\|_2^2}.
\tag{5}
$$

## 3. A counterexample with explicit friction

Use $U=\cos x$ and $F=-2H\sin x+\tfrac12\sin(2x)$. Since $AH=0$,

$$
AF=v(-2H\cos x+\cos(2x))=-v^3\cos x-v.
$$

Thus $g=-v^3\cos x$ differs from $v$ by a term with $\|g-v\|_D\le 2\sqrt{\gamma}$, by (4) and $F_v=-2v\sin x$.

Take $\psi=\operatorname{sgn}(v)(H-1)_+^3$, setting it to zero at $v=0$. This is $C^2$ even at the meeting point since $(H-1)_+\le v^2/2$ and the first two one-sided derivatives there vanish. It is invariant under Hamiltonian motion. Substitution of $E=H$ on the two velocity branches gives

$$
\langle v,\psi\rangle=\frac{2}{Z}\int_1^\infty e^{-E}(E-1)^3dE
=\frac{12}{eZ}>\frac12,\qquad
\|\psi_v\|_2^2\le \frac9{16}\mathbb E_\mu v^{10}=\frac{9\cdot945}{16}<24^2 .
$$

Here $Z\le e\sqrt{2\pi}$. By (5), $\|v\|_D>1/(48\sqrt{\gamma})$. Let $d=\|g-v\|_D/\|v\|_D\le96\gamma$ and $p=D(g,v)/D(v)$. Then $p\ge1-d$ and $\|g-pv\|_D\le\|g-v\|_D$. At $\gamma=1/1000$ we have $p>0$ and (2) is bounded by

$$
1+\frac{\|g-pv\|_D^2}{p^2 D(v)}
\ \le\ 1+\left(\frac{12}{113}\right)^2
\ <\ 1.012\ <\ \frac{11}{9}.
$$

This completes the negative answer with an admissible smooth position weight. The rest proves the stronger statement for the constant weight.

## 4. An equilibrium covariance formula at weak friction

Fix $U=B\cos x$, $B>0$. Take $g$ in the real span of odd powers of velocity. The next argument computes the covariance itself, before forming the ratio. For $E>B$ define

$$
V(E)=\int \sqrt{2(E-U(x))}\,dx,\qquad
J_g(E)=\int \frac{g(\sqrt{2(E-U(x))})}{\sqrt{2(E-U(x))}}\,dx,\qquad
K_g(E)=\int_0^\infty e^{-s}J_g(E+s)\,ds .
$$

We claim that for these observables, writing $D$ at friction $\gamma$,

$$
\lim_{\gamma\downarrow0}\gamma D(g,h)=
\frac{2}{Z}\int_B^\infty e^{-E}\frac{K_g(E)K_h(E)}{V(E)}\,dE .
\tag{6}
$$

The expression for displacement is consistent with [Hairer and Pavliotis, Eq. (2.8)](https://arxiv.org/abs/0707.2352) after normalizing the period. We require the mixed covariance and that of higher powers.

### A bound by a distance and the matching lower bound

Let $\mathcal H$ be the real Hilbert space of odd $L^2(\mu)$ functions with weak velocity derivative in $L^2(\mu)$, with norm $\|\psi_v\|_2$. The conditional Gaussian Poincaré inequality controls the $L^2$ norm because the conditional means vanish. Odd $L^2$ functions act on $\mathcal H$ by the $\mu$ pairing.

For smooth odd $h$ of polynomial growth with polynomially bounded derivatives, solve $-S\phi=h$ at fixed $x$ by setting $\phi(x,0)=0$ and

$$
\phi_v(x,v)=e^{v^2/2}\int_v^\infty h(x,w)e^{-w^2/2}\,dw .
$$

Oddness makes the derivative even and gives polynomial growth also at the negative end. Integration by parts gives $\|\phi_v\|_2=\|h\|_{\mathcal H^*}$, since the pairing with $\psi$ is $\langle\phi_v,\psi_v\rangle$ and $\phi\in\mathcal H$. One can first test on smooth functions and then cut off and mollify in the weighted Sobolev norm. From (4), $\sqrt{\gamma D(h)}\le\|h\|_{\mathcal H^*}$.

For each fixed smooth periodic $F$ even and compactly supported in $v$, apply the last bound to $g-AF$ and (4) to $AF$. The resulting upper bound for $\sqrt{\gamma D(g)}$ is $\|g-AF\|_{\mathcal H^*}+\gamma\|F_v\|_2$. Taking the upper limit first and then the infimum over $F$ gives

$$
\limsup_{\gamma\downarrow0}\sqrt{\gamma D(g)}
\le \sup_{\psi\in\mathcal H,\ \|\psi_v\|_2\le1,\ A\psi=0}
|\langle g,\psi\rangle|.
\tag{7}
$$

Indeed the distance to the closure of the linear space of such $AF$ in the Hilbert dual is the supremum over its unit annihilator. Annihilation is precisely the distributional equation $A\psi=0$ by skew symmetry, invariance of the density and parity. Odd tests $F$ add no condition. Conversely, (5) bounds the lower limit from below by the same supremum restricted to smooth invariants. We now verify density, including the condition at the separatrix.

### Identifying the invariant space

Away from the two critical energy levels the Hamiltonian field is nonzero. In flow coordinates consisting of energy and local time along the orbit, the distributional equation says the time derivative vanishes. This follows by the smooth coordinate change in each small flow box, or by integrating the equation along the measure-preserving flow. Using a countable cover and Fubini gives constancy almost everywhere on each connected orbit for almost every regular energy. The critical levels have zero area. For $-B<E<B$ each orbit contains both signs of velocity, so an odd invariant vanishes there. For $E>B$ there are two rotating components and hence

$$
\psi(x,v)=\operatorname{sgn}(v)u(H)\mathbf 1_{\{H>B\}}.
$$

On almost every fixed position slice, $\psi$ is locally Sobolev in $v$, thus has a continuous representative. Taking such a slice with $U(x)<B$ and changing variables at the positive crossing of $E=B$ shows $u(B)=0$ in the trace sense and $u$ is locally absolutely continuous up to $B$. This excludes a jump at the threshold. Substitution gives

$$
\|\psi_v\|_2^2=\frac2Z\int_B^\infty e^{-E}V(E)|u'(E)|^2\,dE,\qquad
\langle g,\psi\rangle=\frac2Z\int_B^\infty e^{-E}J_g(E)u(E)\,dE .
$$

Every $u\in C_c^\infty(B,\infty)$ yields a smooth invariant with both signs separated from zero. The derivatives of these test functions are dense in $L^2(w\,dE)$ for $w=e^{-E}V(E)$. Indeed if $q$ is orthogonal to them, $(wq)'=0$ in distributions. A nonzero constant $wq$ would require $\int_B^\infty 1/w<\infty$, impossible since $V(E)\le\sqrt{2(E+B)}$. Thus these invariants are dense in the required derivative norm. In particular the upper and lower limits agree.

On this core, integration by parts replaces $J_g u$ in the last pairing by $K_g u'$ under the exponential weight, since $(e^{-E}K_g)'=-e^{-E}J_g$. The representing function in the derivative space is $K_g/V$. It is square integrable there because $V(B)>0$ and $K_g$ grows polynomially. Taking the squared dual norm gives (6) on the diagonal, and polarization proves (6) in general.

## 5. Constant weight and a strict gap

For displacement $K_v=1$. Let $X\ge0$ have density proportional to $e^{-x}/V(B+x)$. For $g=v^{2k+1}$, $K_g$ is strictly positive on the rotating energies, so (6) implies $D(g,v)>0$ for all sufficiently small positive frictions. Using (2) and (6) gives the iterated limit

$$
\frac{\mathbb E[K_g(B+X)^2]}{(\mathbb E K_g(B+X))^2}.
\tag{8}
$$

For the cubic $J_g=2E$ and $K_g=2(E+1)$ since the position mean of $U$ is zero. Thus (8) equals

$$
1+\frac{\operatorname{Var}(X)}{(B+1+\mathbb E X)^2}.
$$

The tilt $1/V(B+x)$ is decreasing. Relative to the probability density $xe^{-x}$ of mean two it reduces the expectation of $x$, so $\mathbb E X^2\le2\mathbb E X$. This uses only the nonpositive covariance of oppositely monotone functions, obtained by taking two independent copies and multiplying differences. Therefore $\operatorname{Var} X\le1-(\mathbb E X-1)^2\le1$. Taking $B=2$ gives a value strictly below $10/9$.

For $k\ge1$, $J_g(E)=2^k\int (E-U)^k dx$. The nonnegative covariance of $E-U$ with its $(k-1)$-st power gives $0\le J'_g(E)\le(k/E)J_g(E)$. Thus $0\le K'_g(E)\le(k/B)K_g(E)$. In (8) bound the denominator below by $K_g(B)^2$, and use $K_g(B+x)\le K_g(B)e^{kx/B}$. By the decreasing tilt now relative to $e^{-x}$, (8) lies between one and $1/(1-2k/B)$ whenever $B>2k$. This proves both the large-amplitude statement and the choice $B=6k$ for $k\ge2$ via (3).

Finally, the finite-time uncertainty product in [Fischer, Chun and Seifert, Eqs. (31)–(32)](https://arxiv.org/abs/1912.01469) has an overall factor two relative to our normalization. At the fixed violating parameters its half tends to $R$ by definition. For the free weak-drive side the stationary velocity is a shifted Gaussian Ornstein–Uhlenbeck process. As the shift $f/\gamma$ goes to zero the finite-lag covariance converges to its Hermite expansion at equilibrium and the current divided by the shift tends to $b_1$. Each exponential mode contributes its integral with factor $(1-s/T)_+$, tending to $1/(m\gamma)$ as $T\to\infty$. Thus the free half tends to (3). A strict long-time reversal of the inequality also violates the proposed all-times comparison at all sufficiently large finite times. No claim of failure at short times is needed.
