# A focusing test for global evolution of the local planar Vicsek equation

## 1. Equation and main result

Use $d\theta/(2\pi)$ on the circle. Write $\langle\cdot\rangle$ for this average, $e_\theta=(\cos\theta,\sin\theta)$, $e_\theta^\perp=\partial_\theta e_\theta$, $\rho=\langle f\rangle$, $J=\langle e_\theta f\rangle$, $Qf=f-\rho$. Consider
$$
 (\partial_t+e_\theta\cdot\nabla_x)f=\partial_\theta^2 f-
 \partial_\theta((J\cdot e_\theta^\perp)f),\qquad x\in\mathbb R^2. \tag{1}
$$
The initial data are nonnegative, smooth and compactly supported in space. The drift uses the moment at the **same point**, without spatial smoothing or normalization.

For $r\in(0,1]$ define a free-flight displacement cost
$$
 d_r(x;y,\phi)=\frac{|(x-y-r^2 e_\phi)\cdot e_\phi|}{r^4}
 +\frac{|(x-y-r^2 e_\phi)\cdot e_\phi^\perp|}{r^3},
\quad
 K_r(g)=\sup_x r^{-6}\int_{\mathbb R^2}\langle(1+d_r)^{-12}g(y,\phi)\rangle_\phi\,dy .
$$
The test uses the data at the beginning of a time interval. Put $K=\sup_{0<r\le1}K_r(f_0)$.

**Theorem 1.** There are absolute constants $\varepsilon,C>0$ such that $K\le\varepsilon$ implies global existence in the class of PC-747, with uniqueness among smooth solutions. Moreover,
$$
 \|\rho(t)\|_\infty\le C K/\sqrt t,\quad \|f(t)\|_\infty\le C K/t
 \quad(0<t\le1),
$$
$$
 \|f(t)\|_\infty+\sqrt{t}\,\|Qf(t)\|_\infty\le C K\qquad(t\ge1). \tag{2}
$$
These bounds do not assert divergence as $t\downarrow0$. Smooth data give boundedness including zero. The constants do not involve the total mass, support diameter or any derivative of the initial data. Section 5 gives examples with arbitrarily large spatial density, phase density and total mass simultaneously. A necessary condition for breakdown at $T_*<\infty$ is that for each $s<T_*$ with $T_*-s\le1$ there exists $0<r<\sqrt{T_*-s}$ with $K_r(f(s))\ge c>0$.

A separate [macroscopic limit](diffusion.md) explains the additional conclusion about the flux. This is a sufficient condition, leaving open the alternative for unrestricted initial data.

### Continuation

For clarity, the smooth continuation argument used here is as follows. In integer $H^m_{x,\theta}$, $m\ge4$, apply derivatives, integrate the divergence in $\theta$ by parts, and absorb half the angular dissipation. The transport commutator involves only derivatives of order at most $m$. The ordinary Sobolev product bound and $\|J\cdot e_\theta^\perp\|_{H^m}\le C_m\|f\|_{H^m}$ give
$$
 \frac{d}{dt}\|f\|_{H^m}^2+\|\partial_\theta f\|_{H^m}^2
 \le C_m(1+\|f\|_\infty^2)\|f\|_{H^m}^2.
$$
Local construction follows by freezing $J$ at the preceding iterate, starting from $f_0$. The same estimate before the tame bound, using the algebra estimate instead, bounds the iterates on a common interval by twice the initial $H^m$ norm. The difference in $L^2$ after absorbing the angular derivative has squared norm bounded in time supremum by $C t e^{Ct}$ times the preceding squared difference, with $C$ depending on this common bound. Smooth linear iterates are obtained from the drift diffusion with the frozen smooth bounded coefficients, or by Fourier truncation and the same energy estimate. Interpolation gives convergence in lower norms. Higher regularity propagates on this interval by the tame product estimate (the higher squared norm of the previous iterate enters linearly under a time integral, so iteration is bounded by the exponential series). This also proves uniqueness and continuation while the phase supremum is bounded. The drift diffusion preserves positivity and mass, and unit speed keeps the support inside the initial support enlarged by distance $t$. Thus smooth existence implies the $L^1,L^2$ continuity and angular energy requirement in the question. See also [BM, BF] for existing local theories.

## 2. A short-time bound from straight flights

Assume for a moment that a deterministic smooth field $J$ in (1) obeys $\sqrt{s}\|J(s)\|_\infty\le1$ on $(0,t]$, $t=r^2\le1$. The transition density on the angular lift, from $(y,\phi)$ to $(x,\theta)$, satisfies for any fixed $N$
$$
 p(0,y,\phi;t,x,\theta)\le C_N r^{-8}
 (1+d_r(x;y,\phi)+|\theta-\phi|/r)^{-N}. \tag{3}
$$
The proof is included since a change of drift over the full interval starting at zero could accumulate an uncontrollable logarithm.

First, for the free motion on the lift, the supremum of the density on a time interval $\ell$ comparable to $t$ is $O(r^{-8})$. This follows from Perruchaud [P, Theorem A], translation and rotation, and the change from angular generator $\tfrac12\partial_\theta^2$ to $\partial_\theta^2$ by doubling time and halving spatial displacement. Times bounded away from zero follow by composition. The same applies to reversed free transport.

Use the three successive intervals of lengths $t/2,t/4,t/4$. On either last quarter the angular drift $a=J\cdot e_\theta^\perp$ and its angular derivative have magnitude at most $C/r$. The forward kernel row on such a quarter has $L^2$ norm at most $C r^{-4}$ and the reversed kernel column satisfies the same estimate. Indeed test against $g$ in $L^2$, write the expectation under free paths using the Girsanov density, and apply Cauchy–Schwarz. The square expectation of that density is uniformly bounded since $\int \|a\|_\infty^2 ds\le C$. The free expectation of $|g|^2$ is at most $C r^{-8}\|g\|_2^2$. For a column, the reversed evolution has transport and drift with opposite signs in the path generator, time-reversed coefficients and potential $-\partial_\theta a$. Its extra exponential is at most $\exp(Cr)$. In both estimates the kernel restricted to paths with angular excursion greater than $Br$ from their starting end has $L^2$ norm at most $C r^{-4}\exp(-cB^2)$. Apply the same inequality with the excursion event in the density factor, use its fourth moment and the free Brownian maximum bound. Constants can absorb all $B\le1$. These are estimates on restricted positive path kernels. The reversed representation with intermediate angle restrictions follows by composing transition kernels with indicator multipliers and then using continuity of paths.

On the first half only use the forward probability, bounded by one, with the same Gaussian excursion tail under the drifted law. Indeed the drift contributes at most $2r$ to the angle on that interval. Compose the two quarter kernels using their $L^2$ bounds at the common intermediate point, then integrate against the first-half probability. If all three excursions are at most $Br$, the entire angle stays within $CBr$ of $\phi$ for $B\ge1$, by continuity at the joins. The longitudinal flight error is at most $C B^2 r^4$ since $1-\cos u\le u^2/2$, and the transverse one at most $C B r^3$ since $|\sin u|\le|u|$. Therefore if the endpoint cost in (3) is large, some excursion exceeds $Br$ for $B$ a sufficiently small multiple of its square root. The three restricted bounds give (3), taking arbitrary polynomial order.

Sum over lifts of the final angle or integrate over it. With $N$ large this gives
$$
 \|f(t)\|_\infty\le C r^{-2} K_r(f_0),\qquad
 \|\rho(t)\|_\infty\le C r^{-1} K_r(f_0). \tag{4}
$$
In the sum the spacing is $2\pi/r\ge 2\pi$, while integration gains a factor $r$. Normalization of angular measure changes only constants. Since $|J|\le\rho$, a first crossing of $\sqrt t\|J(t)\|_\infty=1$ is impossible for $K$ sufficiently small. If no crossing occurs before a putative finite endpoint in $(0,1]$, (4) and continuity at zero permit continuation. This proves the short-time claim. Applying the same argument starting at any $s$ gives the necessary condition at breakdown by evaluating (4) at the first crossing. For smooth data $K_r\le C r\|f_0\|_\infty$ by direct integration.
## 3. Free evolution at large times

Write $P_t$ for the free forward evolution of densities on $\mathbb R^2\times S^1$. For $t\ge1$, let $G$ be the spatial convolution kernel with two angle indices for
$\nabla_x^k Q^i P_t \partial_\theta^j$, $i,j,k=0,1$, using the identity for power zero. In the input derivative case integrate by parts in the input angle. Uniformly in both angles, for $0\le\alpha\le1$,
$$
 \int_{\mathbb R^2}(1+|x|^\alpha)|G(x)|\,dx
 \le C t^{-(i+j+k-\alpha)/2}. \tag{5}
$$
For $\alpha=0$ this gives the unweighted estimate. For $i=j=1$ the spatial integral **without absolute values** is $O(e^{-t})$ if $k=0$, and zero if $k=1$.

Here are details to justify the endpoint operator bounds. With spatial Fourier variable $\xi$, the generator is
$L_\xi=\partial_\theta^2-i\xi\cdot e_\theta$. At $\xi=0$ the simple constant mode has a spectral gap of one. On a sufficiently small ball the simple eigenvalue $\lambda$ and its projection $\mathcal P_\xi$ are analytic by the resolvent Neumann series on a small contour. The right eigenfunction normalized to have mean one is $1-i\xi\cdot e_\theta+O(|\xi|^2)$, so averaging the eigenvalue equation gives $\lambda=-|\xi|^2/2+O(|\xi|^3)$. The adjoint has conjugated data for real $\xi$. Thus the smooth two-angle kernel of $Q^i\mathcal P_\xi \partial_\theta^j$ vanishes to order at least $i+j$ at zero, one power from each end independently. The eigenfunctions and their angular derivatives are analytic in this neighbourhood by the circle equation and regularity, or by inserting fixed positive-time factors on both sides of the projection.

For completeness the rest of the evolution can be estimated using the time-one operator. Its angular kernel, with any fixed number of angular or Fourier-variable derivatives, is rapidly decreasing in $\xi$. The free motion is hypoelliptic by the angular vector field and its first and second brackets with transport, giving both spatial directions. Hörmander's theorem [H] gives smooth positive-time kernels, with smooth dependence on the starting point also following from translations and rotations. The spatial support is compact by finite speed. Hence Fourier integration by parts proves the assertion uniformly also for times in $[1,2]$. For $\xi\ne0$ the time-one operator is a strict $L^2_\theta$ contraction. It is compact, and equality for a maximizing vector would force zero angular gradient throughout the time interval by the $L^2$ energy identity. The potential cannot preserve a nonzero constant in angle. Norm continuity and decay then give a uniform strict contraction outside a ball about zero. Inside a sufficiently small ball the time-one operator times $I-\mathcal P_\xi$ also has norm bounded below one by continuity at zero.

Factor the time evolution into two end pieces of durations in $[1,2]$ and integer unit steps between them for $t\ge3$. Put the complementary projection on the unit steps in the small-frequency remainder, using commutation and idempotence. Derivatives in $\xi$ of any fixed order cost at most polynomial factors in $t$ by the product rule, with strict contraction on all undifferentiated interior steps. The end kernels absorb the angular derivatives and give arbitrary decay at high frequency. With a smooth frequency cutoff, these bounds make the remainder exponentially small in every fixed spatial Schwartz seminorm. Bounded times are covered by the fixed-time argument.

For the principal term insert the cutoff and set $\eta=\sqrt t\,\xi$. Multiplication by $t^{(i+j+k)/2}$ leaves a uniformly Schwartz family in $\eta$, by the vanishing orders, the Taylor bounds for $\lambda$ and $\operatorname{Re}\lambda\le-c|\xi|^2$. Inversion and scaling prove (5). The signed integral follows by setting $\xi=0$ and using the circle heat kernel on mean-zero functions.

## 4. Closing the long-time estimate

Reset time to zero with data $g=f(1)$ from (4). We prove a uniform bound for sufficiently small $a_0=\|g\|_\infty$. Fix $0<\alpha<1$, write $R_s=\sqrt{1+s}$ and
$$
 [u]_*=\sup_h \frac{\|u(x+h,\theta)-u(x,\theta)\|_\infty}{(1+|h|)^\alpha}.
$$
Use the control quantity
$$
 X=\sup_{0\le s\le t}\big(\|f_s\|_\infty+R_s^\alpha[f_s]_*
  +R_s\|Qf_s\|_\infty+R_s^{1+\alpha}[Qf_s]_*\big).
$$
Here $f_s$ denotes the restarted solution at time $s$. The angular average of $e_\theta$ vanishes. Thus $F_s=(J_s\cdot e_\theta^\perp)f_s$ obeys
$$
 \|F_s\|_\infty\le X^2/R_s,\qquad [F_s]_*\le C X^2/R_s^{1+\alpha}.
$$
We show $X\le C(a_0+X^2)$ while $X\le1$. On $0\le t\le4$ this holds for small $a_0$ by the scalar bound $\dot{\|f\|}_\infty\le\|f\|_\infty^2$ in upper derivative form and $[u]_*\le2\|u\|_\infty$.

For $t\ge4$ split
$$
 f_t=P_tg-\int_0^{t-1} P_{t-s}\partial_\theta F_s\,ds+Z_t,\qquad
 Z_t=f_t-P_1 f_{t-1}. \tag{6}
$$
The free term has all the required bounds by (5) and the estimate of a translation difference by the smaller of twice the supremum and $|h|$ times the first derivative supremum. For the integral without $Q$, use (5) at lags $u=t-s\ge1$. The supremum costs $C X^2\int_0^{t-1}u^{-1/2}R_s^{-1}ds\le C X^2$. For a translation divide by $(1+|h|)^\alpha$ and interpolate the derivative and undifferentiated kernel bounds. The cost is $C X^2\int_0^{t-1}u^{-(1+\alpha)/2}R_s^{-1}ds\le C X^2 R_t^{-\alpha}$. With $Q$ on the early portion $s\le t/2$ the extra factor $u^{-1/2}$ gives the desired $C/R_t$ improvement.

The late projected portion is the borderline one. For $1\le u\le t/2$ subtract the value $F_s(x,\cdot)$ inside the spatial convolution. For $k=0,1$, (5) gives
$$
 \|\nabla_x^k QP_u\partial_\theta F_s\|_\infty
 \le C X^2 \big[R_t^{-1-\alpha}u^{-1-(k-\alpha)/2}
 +\mathbf1_{k=0}R_t^{-1}e^{-u}\big]. \tag{7}
$$
Integration with $k=0$ gives $C X^2/R_t$. To estimate translation differences the signed-integral term can be handled separately as the angular heat derivative times $F_s$ at the same position. For clarity, use the following direct split, which does not differentiate $F_s$.
Put $H_0=1+|h|$. Up to $u=H_0^2$ bound the two subtracted expressions separately by the first term in (7) for $k=0$. The corresponding signed-integral contributions differ by at most $C e^{-u}X^2 H_0^\alpha R_t^{-1-\alpha}$. Beyond $H_0^2$ use $|h|$ times the full $k=1$ bound in (7). The two power integrals are bounded using
$$
 \int_1^{H_0^2} u^{-1+\alpha/2}du
 +H_0\int_{H_0^2}^\infty u^{-3/2+\alpha/2}du\le C_\alpha H_0^\alpha .
$$
This gives the desired translation bound without a logarithmic loss.

**Last unit.** Write $U_a$ for the one-unit density propagator at a prescribed field $a=J\cdot e_\theta^\perp$. On fields with $\sup |J|\le1$,
$$
 \|(U_a-U_{\tilde a})u\|_\infty
 \le C\|J-\tilde J\|_{\infty,[t-1,t]}\|u\|_\infty . \tag{8}
$$
Indeed on free reversed paths the weight is the exponential of a Brownian integral with integrand $-a/\sqrt2$, its negative half quadratic variation, and the time integral of the potential $-\partial_\theta a$. The two log weights differ in $L^2$ by at most $C\|J-\tilde J\|_\infty$ by Itô isometry. Both weights have bounded second moments, so $|e^b-e^c|\le(e^b+e^c)|b-c|$ suffices. This uses boundedness of both $a$ and its angular derivative without differentiating the prescribed spatial field. Apply (8) first against zero, and then to the translated field and original field. The two terms for the translation difference act respectively on $f_{t-1}$ and its translation difference. It follows that $\|Z_t\|_\infty\le C X^2/R_t$ and $[Z_t]_*\le C X^2/R_t^{1+\alpha}$. The same holds up to a factor two after $Q$.

This proves the asserted quadratic inequality. The running supremum is continuous on smooth finite intervals (the denominator in the difference norm is at least one). A small-data continuity argument gives $X\le C' a_0$ independently of the interval. Continuation and the short-time estimate give Theorem 1.

## 5. What the condition permits

**Small spatial density with arbitrary angular distribution.** One has $K\le C\|\rho_0\|_\infty$, even if the angles are prepared differently at every position. Indeed, writing $d=d_r(x;y,\phi)$,
$$
 \big||x-y|-r^2\big|\le C r^4(d+d^2)
$$
by expanding the squared distance and using $|x-y|+r^2\ge r^2$. The envelope is bounded by $C(1+||x-y|-r^2|/r^4)^{-6}$. Its planar integral is $O(r^6)$ by radial integration.

**Large spatial peaks.** For fixed nonnegative smooth $\psi$ supported on the unit disk, with a positive lower bound on the half disk, an isotropic bump $g=H\psi(y/\sigma)$, $0<\sigma\le1$, satisfies
$$
 c H\sqrt{\sigma}\le K(g)\le C H\sqrt{\sigma}. \tag{9}
$$
For the upper bound use the sets $d_r\le B$ for $B=1,2,4,\ldots$. For each angle the area is bounded by
$C B^2\min(\sigma,r^4)\min(\sigma,r^3)$. The angular fraction is at most $C B\min(1,\sigma/r^2+r)$ since $|x-r^2 e_\phi|\le\sigma+2Br^3$. After summation and division by $r^6$ the bound follows by splitting at $\sqrt\sigma,\sigma^{1/3},\sigma^{1/4}$. On the first two intervals the expressions are bounded by $Cr$ and $C\sigma/r$, on the last two by $C\sigma/r$ and $C\sigma^2/r^5$. For the lower bound use $x=0$, $r=\sqrt{\sigma}/4$ and $d_r\le1$. This set stays inside the half disk and has area comparable to $r^7$ for every angle.

One can use any finite number of such bumps with centres separated by at least ten. At most one centre is within four of the target. For all others the cost is bounded below by $c\,{\rm distance}/r^3$, and the sum of their contributions is at most $C H\sigma^2 r^{30}$ by planar packing. Thus $H=c_0/\sqrt\sigma$ with a fixed sufficiently small $c_0$ permits unbounded peak heights and, by increasing the number of bumps, unbounded total mass. Neither the bound on $K$ nor the decay of the anisotropic part depends on that number. These examples can also have arbitrarily large global $L^2$ norm, hence fall outside smallness in positive-order global Sobolev norms about zero.
