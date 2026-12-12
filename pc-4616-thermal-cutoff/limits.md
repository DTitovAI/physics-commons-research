# A floor for longitudinal increments and a criterion for statistical Euler limits

Denis Titov · 12 December 2026 · Part III of [PC‑4616](README.md)

Use [the cutoff family of Part II](energy.md). The threshold $11/12$ below is for a necessary condition for **strong energy-space compactness**. It is not a proposed critical exponent for the appearance of randomness at a fixed large scale.

## 1. A positive floor without an equilibrium hypothesis

At a positive time $t$, let
$$
 S_p(r,t)=\int_{S^2}\int_{\mathbb T^3}
 |(u(x+re,t)-u(x,t))\cdot e|^p\,dx\,de
$$
with both measures normalized. The following holds for all large $R$, at every deterministic $t\ge h=1/d_*$ up to the fixed horizon. For constants $c_1,c_2>0$ independent of $R,t$, with probability at least $1-e^{-c_1 n}$,
$$
 S_p(r,t)^{1/p}\ge c_2\sqrt{b_R}\min(1,r\Lambda)
 \quad\text{simultaneously for }p\ge2,\ r>0.                    \tag{11}
$$
This is a statement at each time, without a simultaneous claim over uncountably many times.

To see it, use the ordinary density bound in [Part I](kernels.md). For $0<\eta<1$ the probability of
$$
 x_t^TDx_t\le\eta^2 n\theta d_*
$$
is at most the density bound times the volume of the ellipsoid, hence at most
$$
 (C/\theta)^{n/2}(2\pi e/n)^{n/2}
      (\eta^2 n\theta d_*)^{n/2}(\det D)^{-1/2}
 \le(C'\eta)^n .
$$
Take $\eta$ sufficiently small. This determinant argument retains the directions where diffusion is weaker without replacing all diffusivities by the least one.

Parseval and averaging the azimuth around each $k$ give
$$
 S_2(r,t)=\sum_{k\ne0}|\widehat u_k(t)|^2\,F(r|k|),\qquad
 F(y)=\tfrac12\int_{-1}^1(1-z^2)(1-\cos(yz))\,dz .
$$
Indeed a transverse Fourier coefficient has mean squared projection $(1-z^2)|\widehat u_k|^2/2$ at fixed $z=e\cdot k/|k|$. The small-argument limit of $F(y)/y^2$ is $1/15$, the large-argument limit of $F$ is $2/3$, and $F$ is positive for $y>0$. Thus $F(y)\ge c\min(y^2,1)$ on the whole half-line. For every retained mode this controls $c'\min(1,r\Lambda)^2 |k|^2/(\max|k|)^2$. Sum and use $x_t^TDx_t/d_*\ge\eta^2 b_R$. Monotonicity of probability-space norms gives (11).

In particular for an absolute moment bound $\mathbb E S_p(r,t)\le C r^{\zeta_p}$ extending to $r=1/\Lambda$, a necessary condition is
$$
 \boxed{\quad \chi(3+2\zeta_p/p)\le 11/4.\quad}                 \tag{12}
$$
The same condition holds for a time integral on any fixed positive interval. For $\zeta_p=p/3$ this gives $\chi\le3/4$. Thus that bound cannot reach the cutoff along the path of the question. It could hold in an inertial window separated from the cutoff. The dimensional exponent is already suggested by the thermal estimate in [Eyink and Peng, §2, equation (22)](https://arxiv.org/pdf/2409.13103). Inequality (11) provides a lower bound for the nonlinear law from deterministic data without independent Gaussian equilibrium modes or a decomposition into independent thermal and fluid parts.

### Moving scales and uniformity in time

The same exponent test applies at larger separations $r_R\asymp R^{-\beta}$ with $0<\beta\le\chi$. A uniform power upper bound there would require
$$
 3\chi+2\beta\zeta_p/p\le11/4 .
$$
For the $p/3$ exponent, $\beta\le (3/2)(11/4-3\chi)$. Equivalently the smallest separation supporting that upper bound on the unfiltered field must be at least of order $b_R^{3/2}$ if it is above the cutoff length. For every allowed $\chi>3/4$ this exceeds the Kolmogorov length $R^{-3/4}$ by a factor tending to infinity, even though the constant can be tiny. The claim concerns absolute increments of the full field, **not** filtered velocity or signed third moments. In particular, under $\chi<11/12$, any uniform bound on the time integral of a positive power of the spatial $B^\sigma_{p,\infty}$ norm with $p\ge2$ and $0<\sigma<1$ requires $\chi(3+2\sigma)\le11/4$. Indeed first differences in that norm control $S_p^{1/p}$ by $C r^\sigma$ times the norm, and (11) applies over a time interval of length bounded below in expectation.

In fact, allowing a smaller constant in (11), it holds simultaneously for every $t\in[h,T]$, with failure probability $O_M(R^{-M})$ for every fixed $M>0$. Here are details. Place a deterministic mesh of size at most $R^{-10}$ on that interval, starting at $h$ with at most $2+TR^{10}$ points. The ellipsoid bound holds at every mesh point except on an event of probability at most $(2+TR^{10})e^{-c_1 n}$. Let $L=(D/d_*)^{1/2}$, of norm one. At these points $\|Lx\|_2\ge\eta\sqrt{b_R}$. By (7) for arbitrarily high moments and $b_R=O(R^{1/4})$, one may restrict to $E_*\le R^2$ with failure probability $O_M(R^{-M})$. There the drift in the phase norm is at most $C R^{9/2}$ since
$$
 \|\Pi_\Lambda\mathbb P(u\cdot\nabla u)\|_2
 \le C\Lambda^{5/2}\|u\|_2^2
$$
by Fourier Cauchy–Schwarz and differentiation. On each mesh interval every real driving Brownian increment relative to its left end stays below $R^{-4}$ in absolute value, except on a set of probability at most $4n(2+TR^{10})e^{-R^2/2}$ by reflection. Thus the contribution of additive noise on a mesh interval has norm at most $\sqrt{2n\theta d_*}R^{-4}=o(\sqrt{b_R})$. The drift variation is $O(R^{-11/2})=o(\sqrt{b_R})$ as well. This preserves at least half the lower bound on $\|Lx\|_2$ between mesh points. The deterministic rest of (11) is unchanged.

## 2. Failure of strong tightness

If $\chi\ge11/12$, $b_R$ stays bounded below. Set $r=1/\Lambda$. Uniformly on any strongly compact subset of $L^2_x$, $S_2(r)$ tends to zero as $r\to0$ by uniform translation continuity. This follows by approximation by a finite net of smooth functions. Thus (11) rules out even subsequential strong $L^2_x$ tightness at a fixed positive time. It also rules out strong $L^2_{t,x}$ tightness. Indeed the expected time spent outside the successful event in (11) is at most $h+T e^{-c_1 n}$. With probability tending to one the integrated $S_2$ is at least $cTb_R$ for some constant $c>0$. Use the same compact-set argument in space-time.

If $\chi>11/12$, the norms themselves diverge in probability, since $x^TDx\le 2d_* E$. At $\chi=11/12$, [Part II](energy.md) gives bounded moments of the energy despite the failure of compactness. These conclusions do not rule out low-mode convergence, a weak limit with unresolved stress, or special cancellations in the solenoidal part of such stress.

## 3. A one-component compactness test below the threshold

Suppose $3/4<\chi<11/12$. On a sequence $R\to\infty$, consider the condition
$$
 \lim_{j\to\infty}\limsup_{R\to\infty}
       \mathbb E\int_0^T S_2(r_j,t)\,dt=0
 \qquad\text{for some deterministic }r_j\downarrow0.             \tag{13}
$$
This is equivalent to tightness in strong $L^2_{t,x}$ on that sequence. No power law or uniform control down to the moving cutoff is imposed.

**Sufficiency.** By the bound on $F$, the mean squared space-time energy in $|k|>1/r_j$ is at most a constant times the expression in (13) before the limits. For any fixed collection of modes, the drift magnitude is bounded by $C_{\rm modes}(1+E_*+\sup_t\|f_t\|_2)$, by moving the convection derivative onto a smooth Fourier test. The finite-mode noise goes to zero in continuous paths in every fixed moment. Hence those coordinates are tight in $C_t$ by (7) and equicontinuity in probability. The tail estimate and finite-mode tightness give tightness in $L^2_{t,x}$. More explicitly, choose a sequence of projections with probabilities of tail errors larger than $2^{-m}$ summable and with arbitrarily small sum. Finitely many early indices at each step can be covered by enlarging the projection. Intersect these bounds with compact restrictions on the projected paths. Finite nets at each accuracy give a totally bounded set in $L^2_{t,x}$.

**Necessity.** On compact subsets translation is uniformly continuous in $L^2_{t,x}$. Use tightness there and the uniform second moment of $E_*$ to bound the expectation on the complementary event. This proves (13) for every such sequence of radii.

## 4. Passage to the equation and global dissipation

Under (13), take any subsequential limit with joint convergence in strong $L^2_{t,x}$ and in continuous paths of each individual Fourier coordinate. These are separable complete metric spaces with a countable product for the coordinates. One can use an almost surely convergent coupling, adding $E_*$ as a tight real coordinate, the energy error $G_T$ from (8) and the noise of every fixed mode. The latter errors vanish. The continuous coordinates agree almost everywhere in time with the strong limit by projection. The coupled bound on $E_*$ gives a weakly continuous $L^2$ representative by approximation by finite Fourier tests, including at 0. Its starting value is the specified deterministic field $u_0$.

Quadratic products converge in $L^1_{t,x}$ by Cauchy–Schwarz. Test first against a fixed solenoidal Fourier mode, which eventually lies inside the cutoff. Its viscous term tends to zero and its noise vanishes. Thus the limit solves the forced Euler equations weakly. This argument only uses the one-component condition, plus the dynamical estimates of Part II.

On an almost surely convergent further subsequence the velocities also converge strongly in space at almost every time by space-time convergence (choose a subsequence with summable expected truncated squared errors, or use uniform integrability from (7)). Passing to (8) yields
$$
 \tfrac12\|u(t)\|_2^2\le \tfrac12\|u(s)\|_2^2+
       \int_s^t\langle u(r),f(r)\rangle\,dr                         \tag{14}
$$
for almost every start $s$ and also for $s=0$, at all $t\ge s$. First use the full-measure set of endpoint times and then weak lower semicontinuity to include every final time. Equivalently the global loss after thermal subtraction has a nonnegative distributional limit in time on the open interval, by (9) and vanishing martingale. This gives **spatially integrated** energy admissibility. It does not prove positivity of a space-dependent local defect, which would require estimates with spatial weights and control of cutoff commutators.

## 5. What would witness a random Euler limit?

With (13), for a fixed test $\phi$ with finitely many modes and a fixed $t>0$, the quantity
$$
 \tfrac12\mathbb E\big|\langle u_R^{(1)}(t)-u_R^{(2)}(t),\phi\rangle\big|^2
$$
for independent replicas from the same initial condition is exactly the variance of the observable. It converges along a jointly convergent subsequence to the corresponding Euler variance, by (7). A positive limsup would therefore suffice to extract a genuinely random statistical Euler solution. Conversely any non-point path law has such a witness among real Fourier coordinates at rational times, by continuity and countability. No positive limsup is assumed or derived in this result. [Part IV](variance.md) gives an upper bound directly at resolved scales.
