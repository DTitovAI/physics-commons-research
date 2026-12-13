# A small pulse loses variation before it meets its neighbors

This is the nonlinear input to [the extension theorem](proof.md). Center at a state $p$ with one genuinely nonlinear direction at that point. Use a constant change to diagonalize $A(0)=Df(0)$ in orthonormal coordinate directions. Label the selected direction 1 and orient it so $\gamma=\partial_1\lambda_1(0)>0$. Write $\lambda_*=\lambda_1(0)$. Norms below are in these coordinates. All constants can depend on the chosen state and flux.

## 1. Estimate and restart class

Let $0<a\ll1$. Consider a compactly supported perturbation $g$ with

$$
 \|g\|_1\le C a w,\quad {\rm TV}(g)\le C a,\quad
 Dg=e_1\,\xi+E,\qquad |E|(\mathbb R)\le C a^{4/3}.
$$

Here $\xi$ is a finite signed measure with nonnegative part to the left of its nonpositive part. One sign may be absent. Its mass need not be zero. These hypotheses hold for the original pulse with $E=0$. Constants in the conclusions can depend on the constants in these assumptions. We prove

$$
 {\rm TV}(V_t^\epsilon g)\le C\left(a^{4/3}+\sqrt{a w/t}\right)             \tag{P}
$$

for every $t,\epsilon>0$, as well as preservation of the displayed hypotheses, with changed constants, at any **one** inviscid small-BV restart. No bound uniform in repeated applications of this lemma to the same pulse is needed.

## 2. Linear start and the travelling-wave decomposition

Let $u=V_t^\epsilon g$. By [Bianchini and Bressan](https://arxiv.org/abs/math/0111321), (1.15)–(1.16), $\|u\|_1\le Caw$, $\|u\|_\infty+{\rm TV}(u)\le Ca$. Use their smallness parameter $d=a^{2/3}$, deliberately larger than the input variation. In physical time their starting time (2.7) is $\tau=c_*\epsilon/d^2$ for a fixed flux-dependent $c_*>0$. For $t\le 2\tau$, compare with the diagonal drift-heat flow $G_t$ of $A(0)$ acting componentwise. Duhamel applied to $(A(0)-A(u))u_x$ gives

$$
 \|\partial_x(u-G_t g)\|_1
 \le C a^2\int_0^t(\epsilon(t-s))^{-1/2}\,ds
 \le C a^{4/3}.
$$

The gradient of $G_tg$ costs at most $Caw/\sqrt{\epsilon t}$. For all widths use the smaller of $Ca$ and $Caw/\sqrt{\epsilon t}$. Since $t\le 2c_*\epsilon/a^{4/3}$, the second is at most $C a^{1/3} w/t$. At $w/t\ge a$ the first is at most $C\sqrt{aw/t}$, while for $w/t\le a$ the second is at most $C\sqrt{aw/t}$ (indeed $a^{1/3}\sqrt{w/t}\le a^{5/6}\le a^{1/2}$). Thus (P) holds in the initial range.

For $t\ge\tau$ we use the quantitative component estimates in BB, in the variables $s=t/\epsilon,\ y=x/\epsilon$. We state the needed implications back in physical coordinates. With $v_i$ the scaled gradient components (the unit-viscosity components divided by $\epsilon$),

$$
 u_x=\sum_i v_i \widetilde r_i,\qquad
 (v_i)_t+(b_i v_i)_x=\epsilon(v_i)_{xx}+F_i,\qquad
 \sum_i\int_\tau^\infty\|F_i\|_1\,dt\le C d^2 .                \tag{A}
$$

Here $\widetilde r_i=r_i(u)+O(|\epsilon v_i|)$, $b_i=\lambda_i(u)+O(|\epsilon v_i|)$, $\sum_i\|v_i\|_1\le Ca$ and $\epsilon\|v_i\|_\infty\le Cd^2$. Specifically, normalized directions equal $r_i(u)$ at zero strength for every admitted speed by (4.16). Use (4.21) and (4.24)–(4.25), the speed cutoff, (5.21) with the actual variation bound $Ca$, (5.23) with $d$, the balance (6.1) and the integrated source estimate (10.5). The last integral is unchanged by scaling, since the physical source is divided by $\epsilon^2$. All the fixed cutoffs in those estimates are chosen before shrinking $d$.

At $\tau$, $\|\partial_x u-\sum e_i v_i\|_1\le C(a+d^2)a$. The linear comparison shows that all but the first component have total $L^1$ norm $O(a^{4/3})$, and that $v_1$ differs in $L^1$ by this order from the scalar drift-heat evolution of $\xi$. Let $Z$ start with that latter scalar density at $\tau$ and solve $Z_t+(b_1Z)_x=\epsilon Z_{xx}$, using the actual speed in (A). Scalar forward evolutions preserve positivity and are $L^1$ contractions. Therefore for all $t\ge\tau$,

$$
 \|u_x-e_1 Z\|_1\le C a^{4/3}.
                                                               \tag{B}
$$

In particular with $W(t,x)=\int_{-\infty}^x Z(t,y)\,dy$,

$$
 \|u-e_1W\|_\infty\le C a^{4/3},\qquad
 W_t+b_1W_x=\epsilon W_{xx},\qquad
 |b_1-\lambda_*-\gamma W|\le D=C a^{4/3}.                     \tag{C}
$$

The last inequality uses (A), (B), and Taylor expansion. This is where the sign and nonvanishing of $\gamma$ enter.

## 3. One turn and a one-sided slope estimate

A scalar forward equation with fixed drift preserves the order of the signs used here. Indeed evolve the positive and absolute negative pieces separately as $P,N$. On $x<y$ the determinant $P(x)N(y)-N(x)P(y)$ is initially nonnegative and has zero boundary value at $x=y$. It obeys the two-variable forward equation with drift $(b_1(t,x),b_1(t,y))$ and diffusion $\epsilon$ in both coordinates. Positivity follows from the absorbing-boundary maximum principle. Apply this first for heat with constant drift from the initial measures and then for (A)'s homogeneous scalar evolution. The argument extends from smooth positive densities by approximation on each finite interval. A bounded drift can also be smoothed first: convergence for positive time follows from the heat integral equation with integrable derivative kernel and bounded pointwise drift approximation. Thus $Z=P-N$ cannot be negative to the left of a positive value. It follows that $W$ rises then falls, allowing either part to be absent. Its two end values are zero and a number of magnitude $\le C a^{4/3}$ by (B).

For $y>x$ and $t>\tau$ one has

$$
 W(t,y)-W(t,x)\le (y-x)/(\gamma(t-\tau))+2D/\gamma.           \tag{D}
$$

For clarity, start with a positive denominator offset in time, small enough that the initial slope bound holds for the smooth initial $W$. Add a strictly positive small constant to $2D/\gamma$. At a first upper contact off the diagonal, $W_x(t,y)=W_x(t,x)=p$ where $p$ is the comparison slope. The diffusion difference is nonpositive. The time derivative of the difference is at most $-p(\gamma(W(y)-W(x))-2D)$, strictly smaller than $-\gamma p^2(y-x)$, the derivative of the comparison line. The diagonal cannot be a contact. On a bounded time interval $W$ has uniform limits at both infinities, and the positive slope rules out unbounded separations. Send the offsets to zero. Equivalently this proof uses the two scalar inequalities from (C) with speeds $\lambda_*+\gamma W\pm D$ on the positive-gradient portions. The comparison uses only the bound (C). For a merely measurable drift one can smooth the bounded error $b_1-\lambda_*-\gamma W$ in the scalar equation, preserving its bound. Uniqueness and uniform convergence follow on compact time intervals from the heat equation and the first-derivative estimate, as detailed below.

If $H_1=\sup W$ exceeds a sufficiently large multiple of $a^{4/3}$, then (D) gives $W\ge H_1/2$ on a left interval of length $\gamma H_1(t-\tau)/4$ at a maximum. By (B) and the mass bound this gives $H_1^2(t-\tau)\le Caw$. For $t\ge2\tau$, the one-turn property gives $\|Z\|_1\le 2H_1+C a^{4/3}$. This proves (P).

## 4. Restart

For any fixed $s>0$, as $\epsilon\to0$ eventually $s\ge2\tau$. Apply (B) and take weak-star subsequences of bounded measures. The turning locations have a limit in the extended real line. On the two open sides of that limit signs are preserved, and any atom there is assigned according to its sign. If the limit is infinite only one sign remains. Since $u(s)$ converges in $L^1$ to $S_s g$, this gives the claimed decomposition of its derivative, with error at most $Ca^{4/3}$. Its mass and total variation bounds follow from BB, and support from finite speed. The same argument with (P) gives the inviscid decay estimate.

### Regularity detail for (D)

For fixed $\epsilon>0$ and fixed finite time, the primitive equation with bounded drift has bounded spatial derivative from its smooth heat initial data by the Volterra estimate with kernel $C(\epsilon t)^{-1/2}$. In the approximation just mentioned let $e_n$ be bounded smooth approximations of the error converging almost everywhere and solve the scalar equation with drift $\lambda_*+\gamma W_n+e_n$. Values are uniformly bounded by comparison, hence the same Volterra bound holds uniformly in $n$. In the difference with $W$, the source $(e_n-e)W_x$ tends to zero in $L^p$ in space-time for every finite $p\ge1$, since $W_x=Z$ is uniformly bounded in both $L^1$ and $L^\infty$. For $p>3$ the heat kernel and its derivative map this source to uniformly vanishing value and gradient on that finite interval by Hölder's inequality in space-time. The remaining terms are bounded by a constant times the value and gradient differences, absorbed on successive short intervals. This justifies passing (D) through such smoothing.
