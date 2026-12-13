# Confinement without any finite-time eigenvalue

**PC-1133. Denis Titov, Independent researcher.**

## 1. Result and scope

The answer to the [Physics Commons question](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) (entry PC-001133) is **yes in every dimension**. We use precisely uniform spatial decay in the question. See [source notes](sources.md) for the distinction from a common compact support.

**Theorem.** Let $d\ge1$. Given any nondecreasing function $f\ge1$ tending to infinity, there is a real radial $C^\infty$ potential $V\ge0$ with all space and time derivatives bounded, including order zero, such that

* $\sup_{t\ge0,\,|x|>R}V(t,x)\to0$ as $R\to\infty$,
* the spatial support at each time is compact, of radius $O(\log(e+t) f(t))$,
* $-\Delta+V(t)$ on $H^2(\mathbb R^d)$ has empty point spectrum for every finite $t\ge0$,
* some normalized solution of $i\partial_t\psi=(-\Delta+V)\psi$ stays uniformly tight in space.

Moreover, the distance in $L^2$ to a time-periodic localized profile, up to a phase $e^{-it}$, decays faster than every inverse power of $1+t$. One can take that profile either stationary or with a genuinely time-varying density on a fixed ball. In the latter case the potential keeps oscillating there at a fixed amplitude.

The mechanism is an embedded mode of an auxiliary, untruncated problem. We remove its far tail from the potential at **every** finite time. The change seen by that wave is integrable in time even though the uniform norm of the perturbation need not be integrable. No condition on the spectra of limiting potentials occurs in PC-1133. Section 7 gives a separate example with a common compact support for signed potentials in dimensions at least five.

## 2. An auxiliary mode at energy one

Write $r=|x|$, $k=(d-1)(d-3)/4$. Start with the radial potential $1/4$ around the origin. The regular real solution of $(-\Delta+1/4)\phi=\phi$ with $\phi(0)=1$ is the spherical average of $\cos(\sqrt3\,x\cdot\omega/2)$ over unit directions. This includes the even solution in one dimension. Set $u=r^{(d-1)/2}\phi$. For positive radii it satisfies

$$
-u''+(k/r^2+W)u=u.
$$

Take $a>2$ large enough that $|k|/a^2<1/8$. Choose $h>0$ smooth with bounded derivatives, decreasing in the weak sense to zero, $h\le1/16$, with $H(r)=\int_a^r h(s)\,ds$ growing faster than $\log r$. A specific choice will follow. Choose a smooth switch $\zeta$ equal to zero up through $a$ and one from $a+1$ onwards, with values in $[0,1]$.

At $a$ use $(u,u')=P(\sin\theta,\cos\theta)$, $P>0$, possible by uniqueness of the scalar ODE. Continue by the **explicit** system

$$
\begin{aligned}
 W&=(1-\zeta)/4+\zeta h(2-\sin 2\theta),\qquad Q=k/r^2+W,\\
 \theta'&=1-Q\sin^2\theta,\qquad
 (\log P)'=\tfrac12 Q\sin 2\theta .
\end{aligned}
$$

Here $W$ is a function of the current angle and radius. There is no fixed-point choice. The right hand side is smooth with bounded derivatives on $r\ge a$ and $|Q|\le3/8$. The solution is global. Direct differentiation gives $u'=P\cos\theta$ and $u''=(Q-1)u$. All joins are smooth. In particular $W$ is strictly positive and has bounded spatial derivatives of every order. On the tail $h\le W\le 3h$.

For $F(\theta)=2\sin 2\theta-\sin^2 2\theta$ the mean over a period is $-1/2$. A bounded periodic primitive of $F+1/2$ is $G=-\cos 2\theta+\sin(4\theta)/8$. Thus

$$
\int_{a+1}^r h(F+1/2)\,ds
 = [hG]_{a+1}^r-\int_{a+1}^r h'G\,ds
   +\int_{a+1}^r h(F+1/2)(1-\theta')\,ds.
$$

The first two terms are bounded by monotonicity. The last is $O(1+\int_a^r h^2)=o(H(r))$ since $h\to0$ and $H\to\infty$. The contribution of $k/r^2$ to $\log P$ is bounded. Consequently

$$
\log P(r)=-H(r)/4+o(H(r)).
$$

The radial $L^2$ integral is a constant times $\int u^2\,dr$. Hence $\phi\in L^2$, and $\Delta\phi=(W-1)\phi\in L^2$ gives $\phi\in H^2$ by Fourier transformation. Normalize $\phi$ to unit norm. In particular, for large $R$,

$$
\|{\bf1}_{r>R} W\phi\|_2^2
 \le C\int_R^\infty h^2 e^{-2H/5}\,dr
 \le C' e^{-2H(R)/5}.                                      \tag{1}
$$

## 3. An optional pulse that never switches off

The stationary version uses $\Phi(t)=\phi$ and $W_*(t)=W$. For a persistent oscillation, take $0<b<a$ so small that $\phi>0$ on $[0,b]$. Let $F_0$ be a nonzero smooth real function compactly supported in $(b/3,2b/3)$. In this ball define

$$
 n=\phi^2+\eta\sin(t)\,r^{1-d}F_0'(r),\qquad
 S_r=-\frac{\eta\cos(t)F_0(r)}{2r^{d-1}n},\qquad S(b,t)=0 .
$$

Use the zero extension of the perturbations where the formulas have removable singularities. For small nonzero $\eta$, $n$ stays uniformly positive. The phase is constant near the origin and zero near $b$. Define

$$
 \Phi=\sqrt n\,e^{iS},\qquad
 W_*=1-S_t+\frac{\Delta\sqrt n}{\sqrt n}-|\nabla S|^2
$$

inside the ball and use $\Phi=\phi$, $W_*=W$ outside. These definitions agree on a collar. The mass change vanishes by integration of $F_0'$. The identity $\partial_t n+2r^{1-d}\partial_r(r^{d-1}n S_r)=0$ verifies the imaginary part of the equation, and the displayed potential verifies the real part. Thus $w(t)=e^{-it}\Phi(t)$ is an exact solution for $W_*(t)$. On the ball $W_*$ is uniformly close to $1/4$ in sup norm as $\eta\to0$, so it remains positive. Smoothness and all derivative bounds follow from periodicity on the compact ball and Section 2 outside. To see genuine driving, one may take $F_0\ge0$. In the core the phase then has a positive value at $t=0$ for $\eta>0$ and vanishes at $\pi/2$, so $1/4-S_t$ there is nonconstant. The density changes in the annulus.

## 4. A cutoff as close to logarithmic as prescribed

Put $L=\log(e+t)$. Choose a smooth nondecreasing $m\ge1$ on $[0,\infty)$ tending to infinity, with all positive-order derivatives bounded, and with $m(L)\le\min(L,f(e^L-e))$ for $L\ge1$. For example, start at one and add unit smooth steps of width one separated by at least two, starting the step up to $j$ only after both upper bounds are at least $j$. Now take

$$
 h(r)=\frac{1}{16\sqrt{m(\sqrt{r+1}/2)}},\qquad
 R(t)=2a+2+L m(L).
$$

In particular $h(r)\gtrsim (1+r)^{-1/4}$ in the tail, as required in Section 2. For large $L$, $\sqrt{R(t)+1}/2\le L$, so

$$
 H(R(t))\ \ge\ (R(t)-a) h(R(t))
 \ \ge\ L\sqrt{m(L)}/16 .
$$

Let $\chi$ be a smooth cutoff equal to one up through one and zero from two onwards, with values in $[0,1]$. Define the actual potential by

$$
 V(t,x)=\chi(r/R(t))\, W_*(t,x).
$$

All derivatives of $R$ of positive order are bounded by the chain rule. In a differentiated cutoff, spatial radii in the transition region satisfy $R\le r\le 2R$, with $R$ bounded below. Thus every mixed derivative of $V$ is bounded. The uniform decay follows from $3h$ on the tail. Its support radius is at most $2R(t)$. By (1),

$$
 \|(V(t)-W_*(t))w(t)\|_2\le C e^{-H(R(t))/5}
 \le C_N (1+t)^{-N}\quad\text{for every }N.
                                                               \tag{2}
$$

## 5. Every frozen Hamiltonian has empty point spectrum

Fix a finite time. The real bounded potential gives the self-adjoint operator on $H^2$. Its form $\|\nabla v\|_2^2+\int V|v|^2$ excludes negative eigenvalues. A zero eigenfunction must be constant, hence zero.

For a putative positive eigenvalue $p^2$, decompose on spheres. In each angular channel of degree $j$ the radial coefficient multiplied by $r^{(d-1)/2}$ belongs to $L^2(dr)$ and solves the exterior radial equation with potential $q=(k+j(j+d-2))/r^2$. A nonzero real solution has $(u,u'/p)=D(\sin\gamma,\cos\gamma)$ with

$$
 \gamma'=p-q\sin^2\gamma/p,\qquad
 (\log D)'=q\sin(2\gamma)/(2p).
$$

Since $q$ is integrable at infinity, $D$ tends to a positive finite limit and $\gamma'\to p$. Each late phase period therefore contributes a fixed positive lower bound to the squared integral. Take real or imaginary parts for a complex solution. Every exterior coefficient must vanish. Radial ODE uniqueness on each compact subinterval of $(0,\infty)$ continues the zero solution inward. For $d=1$ the exterior equation on a half-line is free and uniqueness holds across the whole line. This argument also applies to the signed radial example below at positive energies.

## 6. Selecting one initial datum for all future times

The free interaction representation for the bounded, strongly continuous perturbation gives a unitary propagator $U(t,s)$, for instance by the norm bounds on the iterated integrals on finite intervals. The smooth bounded spatial derivatives also give bounded multipliers on $H^2$ on such intervals. For $T_2>T_1$ the derivative of $U(0,t)w(t)$ is $iU(0,t)(V-W_*)w(t)$. Hence

$$
 \|U(0,T_2)w(T_2)-U(0,T_1)w(T_1)\|_2
 \le\int_{T_1}^{T_2}\|(V-W_*)w(s)\|_2\,ds.
$$

Equation (2) gives a **single** limit $\psi_0$ of norm one. For $\psi(t)=U(t,0)\psi_0$ the distance to $w(t)$ is bounded by the same integral from $t$ to infinity. This proves the asserted rate. The solution is a unitary $L^2$ solution as asked. In fact one may also obtain strong solutions here. The residual has the same superpolynomial decay in $H^2$ by the radial ODE, the exponential bound on $P$ and $H(r)\gtrsim r^{3/4}$ (use half the exponential for integrability). On $H^2$, differentiating $(1-\Delta+V(t))U(t,s)v$ by variation of constants gives growth bounded by $C(1+|t-s|)$ in the graph norm, since $\partial_t V$ is bounded and $\|U(t,s)v\|_2=\|v\|_2$. This identity follows first for smooth data and extends by density. The integral therefore converges in $H^2$ as well.

Outside the fixed ball the profile has the time-independent modulus $|\phi|$. This controls the spatial tails uniformly for large times by the triangle inequality. For the remaining compact time interval the image of the solution is compact in $L^2$. The tail projections converge strongly to zero and are contractions, hence converge uniformly on that compact set. This proves exactly the limit in the question.

**Scope of the radius estimate.** In this construction a cutoff with $R(t)=O(\log(e+t))$ would fail the absolute integrability test (2). Indeed $H(r)=o(r)$ gives $P(r)\ge c_\delta e^{-\delta r}$ for every $\delta>0$. Beyond $2R$ take an interval of fixed length, say $8\pi$, starting at $\max(2R,a+2)$. There $\theta'$ is bounded above and below, so the integral of $\sin^2\theta$ is bounded below. Since $W\ge h\gtrsim (1+r)^{-1/4}$, the residual norm is at least $c_\delta(1+R)^{-1/4}e^{-2\delta R}$. Take $\delta$ sufficiently small. This limitation concerns only this absolute-residual argument.

## 7. A separate common-support example for signed fields

For $d\ge5$ smoothly interpolate a strictly positive radial $\varphi$ between a constant on the unit ball and $r^{2-d}$ for $r\ge2$, and normalize. The tail integral is proportional to $\int_2^\infty r^{3-d}\,dr<\infty$. Put $W_0=\Delta\varphi/\varphi$, smooth and compactly supported. For a nonzero nonnegative smooth radial bump $b_0$ supported inside the unit ball take $V_0=W_0+e^{-t}b_0$. Integration by parts on test functions gives

$$
 \int (|\nabla v|^2+W_0|v|^2)=\int\varphi^2|\nabla(v/\varphi)|^2 .
$$

Approximation in $H^1$ proves nonnegativity and shows locally that equality forces $v$ proportional to $\varphi$. The added bump removes this kernel at every finite time. Section 5 excludes positive eigenvalues. The stationary comparison state $\varphi$ has residual norm $e^{-t}\|b_0\varphi\|_2$, so Section 6 gives confinement. This separate example changes the sign condition and the dimension relative to AIM 445. The common-support, nonnegative three-dimensional problem remains outside these conclusions.
