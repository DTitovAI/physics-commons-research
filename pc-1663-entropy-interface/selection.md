# Companion B. The measure selected by identity viscosity

This companion result for the system in [Theorem 1](proof.md) identifies the loss of boundedness more precisely. Only the step on the **whole line** is considered here. The nonexistence proof does not depend on this result.

**Theorem 2.** Let $A\ge h(0)$, $b=A-h(0)$. Take the two-state step of Theorem 1 and solve

$$
 Y^\nu_t+F(Y^\nu)_x=\nu Y^\nu_{xx},\qquad 0<\nu\le1.
$$

One may also use any uniformly bounded perturbations of the initial step tending to it in $L^1_{\rm loc}$, in all three coordinates. Define $(V_*,U_*)$ by the outer two lines of (5) of the proof, now down to $0<|x|/t<1/2$. Thus $V_*$ diverges logarithmically at the center and $U_*(t,0\pm)=\pm b$. Then as $\nu\downarrow0$, on compact spacetime sets with $t>0$,

$$
 (u^\nu,z^\nu)\longrightarrow (U_*,0)\quad\text{strongly in }L^2,\qquad
 v^\nu\longrightarrow V_* \quad\text{in } L^1 \text{ away from } x=0 .
$$

For the full volume component, locally as measures in $x$, uniformly in time on finite intervals against any fixed compactly supported continuous test,

$$
 v^\nu(t,\cdot)\,dx \rightharpoonup V_*(t,\cdot)\,dx+2bt\,\delta_0 .
$$

The absolutely continuous volume at zero time is zero. The stationary atom for a separating Lagrangian vacuum is classical. Here we show selection by the entire identity-viscosity family, allowing transverse perturbations and requiring no upper bound uniform in viscosity on the states at positive times.

## 1. Uniform integral bounds

For each fixed $\nu$ there is a global bounded-on-strips mild solution. Duhamel's formula with the heat kernel is a contraction on short intervals in the bounded spacetime norm, since the $L^1$ norm of the spatial kernel derivative is $(\pi\nu t)^{-1/2}$ and $F$ is globally Lipschitz. The interval length can be fixed in terms of $\nu$ alone. Standard heat smoothing for positive times follows also by first taking spatial Hölder exponents $0<\alpha<1$ in the formula (the kernel cost is $O_\nu(t^{-(1+\alpha)/2})$), then differentiating with cancellation against Hölder increments and bootstrapping. Alternatively use smooth convolutions of the data and pass the scalar inequalities at fixed viscosity by the same mild formula in locally weighted $L^1$. The initial trace for each fixed viscosity is strong locally by the heat approximate identity and the $O_\nu(\sqrt t)$ Duhamel bound.

Set $\omega(x)=\exp(-\sqrt{1+x^2})$. Then $|\omega'|\le\omega$, $|\omega''|\le 2\omega$. Relative to zero the entropy pair $D_0,Q_0$ satisfies

$$
 (D_0)_t+(Q_0)_x\le\nu(D_0)_{xx},\qquad |Q_0|\le4D_0.
$$

Test with the weight (or its compact truncations and pass to the limit) and apply Grönwall. For $t\le T$ this gives

$$
 \int\omega D_0(Y^\nu(t))\le e^{6T}\int\omega D_0(Y^\nu(0)),\qquad
 \sup_{\nu,t\le T}\int\omega(1+|v^\nu|+(v^\nu_-)^2+(u^\nu)^2+(z^\nu)^2)<\infty. \tag{7}
$$

Indeed $e(v)-e(0)+p(0)v$ grows linearly at $+\infty$ and quadratically at $-\infty$. The other terms are nonnegative and $g''\ge5/2$. In particular the weighted integral of $|\eta(Y^\nu)|+|Y^\nu|$ is uniformly bounded. We use no equiintegrability of the first component.

## 2. Averaging translated comparisons

Fix $L>0$ and the profile $R_L$ of (5). Shift time to $t+\sigma$, $\sigma>0$. For a single translated comparison at $x-y$ set

$$
 W=W(R_L),\qquad J=W\cdot R_L-\eta(R_L),\qquad K=W\cdot F(R_L)-q(R_L).
$$

The relative pair is $\eta(Y)-W\cdot Y+J,\ q(Y)-W\cdot F(Y)+K$. Average **each coefficient** $W,J,K$ over translations $y$ with a smooth nonnegative unit kernel supported in $[-l,l]$. Use bars for these averages. This operation preserves nonnegativity of the averaged relative density $\bar D$ and $|\bar Q|\le4\bar D$.

In the nonviscous part of the differential inequality the source is the average of (2) evaluated at the same state $Y^\nu(t,x)$ for each translation. The fan contribution is nonpositive. In the center, without any bound on $v^\nu$, positivity of $P$ bounds the source above by

$$
 {\bf 1}_{|x-y|\le\kappa(t+\sigma)}
 \left[\frac A{t+\sigma}(|u^\nu|+A)+
 \frac{A p(L)}{\kappa(t+\sigma)}\right],\qquad \kappa=c(L).
$$

By (7) and Cauchy–Schwarz its weighted spatial integral is at most
$C_{T,A}\left(\sqrt{\kappa}/\sqrt{t+\sigma}+\kappa+p(L)\right)$,
where the constant can also depend on the initial uniform bound. The same holds after averaging.

The viscous term after testing with $\omega$ is at most

$$
 \nu\int\{\omega''\eta(Y^\nu)-(\omega\bar W)''\cdot Y^\nu\}\,dx .
$$

This follows directly by twice integrating the viscous terms of the absolute entropy inequality and the three conservation laws, using the sign of the Hessian dissipation. The expression is bounded above by $C_{T,A,L,l}\nu$ by (7). Smoothing the coefficients before integration avoids multiplying a possibly concentrating volume by a second derivative at an edge. Compact weight truncations are justified as in Section 1.

Thus $I=\int\omega\bar D$ satisfies

$$
 I(t)\le e^{4T}\big[I(0)+C_{T,A}(\sqrt{\kappa}+\kappa+p(L))+C_{T,A,L,l}\nu\big]\quad(0\le t\le T). \tag{8}
$$

First let $\nu\to0$ in this estimate. At $t=0$ the uniformly bounded initial data converge strongly with the weight, so $\limsup I(0)\le C_{A,L}(\sigma+l)$ by the width of the exceptional interval for the step. At times $\tau\le t\le T$, $\tau>0$, replacing the averaged shifted coefficients by the unshifted ones changes the integral by at most $C_{T,A,L,\tau}(\sigma+l)$, by Lipschitz continuity of the coefficients and (7). Sending $l,\sigma\to0$ gives

$$
 \limsup_{\nu\to0}\ \sup_{\tau\le t\le T}
 \int \omega D(Y^\nu(t)\mid R_L(t))\,dx
 \le C_{T,A}(\sqrt{c(L)}+c(L)+p(L)). \tag{9}
$$

## 3. Identification and mass

The exact decomposition for these comparisons is

$$
 D=e(v)-e(V)+p(V)(v-V)+\tfrac12(u-U)^2+g(z)+\varepsilon c(v)^2\tanh^2 z .
$$

Let $L\to\infty$ in (9). The reference velocities converge in weighted $L^2$ uniformly on bounded time intervals by the shrinking central strip. The asserted velocity and transverse convergence follows. Off the center on any compact set, $V_L=V_*$ is eventually bounded independently of $L$. For $V$ in a compact interval the first three terms (the relative potential) control a fixed positive multiple of $\min\{|v-V|^2,|v-V|\}$ by local strict convexity and convex continuation. This gives the asserted off-center convergence. In particular $P(v^\nu,z^\nu)\to p(V_*)$ in local $L^1$ in spacetime, using $P\le C(1+v_-)$, (7), and convergence in measure off the center.

For any smooth compactly supported $\phi$ the first equation gives

$$
 \int v^\nu(t)\phi=\int v^\nu(0)\phi-
 \int_0^t\int u^\nu\phi'+\nu\int_0^t\int v^\nu\phi'' .
$$

The last term is $O_T(\nu)$ by (7). Velocity convergence suffices uniformly in the upper time limit by using (7) on a short initial interval and then sending its length to zero. For $x\ne0$ we have $\partial_t V_*=\partial_x U_*$, but the distributional derivative in $x$ includes the jump $2b\,\delta_0$. The time derivative of $V_*$ has no atom on this fixed line. This follows by restricting to $|x|>\epsilon$ and passing to the limit using local integrability of the logarithm and its interior time derivative $1/(t-|x|)$ on $|x|<t/2$. Also $\|V_*(t)\|_1=O(t)$. Integration in time therefore gives exactly $2bt\,\delta_0$ in addition to $V_*\,dx$. Bound (7) extends the limit to continuous compactly supported tests. No subsequence is needed.
