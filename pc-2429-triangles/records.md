# A space-time sampling obstruction from the Navier–Stokes equations

Denis Titov (DTitovAI) · PC‑2429 · 12 December 2026

## 1. Result

Consider statistically stationary incompressible Navier–Stokes velocities on a fixed three-dimensional torus of side $2\pi$ in large-scale units. Use normalized spatial volume and normalized angular measure. A random spatial origin permits the use of [the fixed-distance comparison](triangle.md). We do not need an assumption of exact isotropy on the torus. Use spherical averages and, when isotropic, identify them with the moments along a fixed direction.

Take viscosity $\nu>0$ varying along a sequence. It suffices that the finite Fourier projections satisfy the equation, with finite moments used below. The force can be time dependent but has a uniformly bounded $L^p$ norm in space and ensemble at the orders in question, uniformly in time and viscosity, and is supported on a fixed finite set of low modes. An additional additive white-in-time force in a fixed finite low band has zero projection into all the bands used below. Classical solutions suffice. For velocity Galerkin calculations the auxiliary bands must lie inside the projection. We assert no regularity or existence result for general three-dimensional solutions.

Let $S_j(s)$ be the ensemble, space and direction mean of $|\delta_e u\cdot e|^j$ at distance $s$, in fixed dimensionless units. Let $\widehat S_{j,T}(r)$ be the same space and direction average, then averaged over a single time record of duration $T$, without ensemble averaging. By stationarity $\mathbb E\widehat S_{j,T}=S_j$.

**Theorem.** Suppose $r\downarrow0$ is in an inertial window on which, for each fixed even $j\ge2$,
$$
 S_j(s)=s^{\zeta_j+o(1)}
 \quad\text{uniformly for }r^{1+\epsilon_0}\le s\le r^{1-\epsilon_0},
                                                               \tag{1}
$$
for some $0<\epsilon_0<1$. Positivity of these moments is understood. The assumption is on a power-width neighborhood, not on the whole spectrum. In particular it requires absolute moment exponents with common large-scale normalization. Two-endpoint slopes alone would not suffice.

If $\zeta_j\to S$ with $4<S<\infty$, then for $0\le\tau<S-4$, $1\le T\le r^{-\tau}$ and any $0<\eta<S-4-\tau$, there is a threshold order such that for every larger fixed even $q$ there exist events $E_r$ satisfying
$$
 \boxed{\quad
 \mathbb P(E_r)=O(r^{S-4-\tau-\eta}),\qquad
 \mathbb E[\widehat S_{q,T}(r){\bf1}_{E_r^c}]=o(S_q(r)).
 \quad}                                                       \tag{2}
$$
Consequently $\widehat S_{q,T}(r)/S_q(r)\to0$ in probability although its mean equals 1. No temporal independence or mixing estimate is used. Conversely, if for arbitrarily large fixed even orders such ratios retain a nonzero probability of exceeding a positive constant along a sequence with the stated record budget, finite saturation subject to (1) must obey $S\le4+\tau$. The probability and the constant may depend on the fixed order.

For instance, **if** $S=7.3$ and (1) holds, every $\tau<3.3$ is insufficient for representative records of all sufficiently high orders. This does not turn 7.3 into a measured value, identify the first affected order or prove that a longer record suffices.

## 2. Elementary analytic tools

At fixed time write
$$
 D_j(s,t)^j=\int_{S^2}\|\delta_e u(t)\|_{L_x^j}^j\,de .
$$
By [the triangle comparison](triangle.md), $\mathbb E D_j(s,t)^j\le C_j S_j(s)$ for $j>1$. A useful fact is that for any $|h|\le2s$,
$$
 \|u(\cdot+h)-u\|_{L^j_x}\le C D_j(s,t).
$$
To see this first take $|h|\le s$. Choose independent uniform unit vectors $e,f$ in three dimensions. The sum $s(e+f)$ has density $1/(8\pi s^2 |y|)$ inside $|y|<2s$, as follows from the uniform cosine of the angle. Thus the volume mean of the $j$th power of the translation norm over that ball is bounded by $C^j D_j^j$ using two translations. Average the decomposition $h=y+(h-y)$ over $|y|\le s$, so both arguments lie in that ball. For $|h|\le2s$ double the half-step. Iteration gives
$$
 \|u(\cdot+h)-u\|_{L_x^j}\le C(1+|h|/s)D_j(s,t) .            \tag{3}
$$
Translation norms here are on the torus even for translations represented on its cover.

Choose a smooth real radial low-pass symbol $\phi$ equal to 1 for $|\xi|\le1$ and zero for $|\xi|\ge2$. Let $P_s$ have symbol $\phi(s\xi)$, and $B_s=P_{s/2}-P_s$. By (3) and periodization of rapidly decreasing kernels,
$$
 \|u-P_su\|_j+s\|\nabla P_su\|_j+\|B_su\|_j
 \le C_j D_j(s,t).                                          \tag{4}
$$
For example, derivative kernels have integral zero, so one inserts the increment inside each convolution. The constants are independent of $s,\nu$.

## 3. Cost of a large band during the record

Let $v=B_su$ where $s$ is small enough that $B_s$ annihilates all forcing, and $\mathbb P$ denotes the Leray projection. We claim for $p\ge2$ even
$$
 \mathbb P\!\left\{\sup_{0\le t\le T}\|v(t)\|_\infty>s^h\right\}
 \ \le\ C_p s^{-3-hp}
    \left[S_p(s)+\frac{T}{s}\sqrt{S_p(s)S_{p+2}(s)}\right].  \tag{5}
$$

To remove transport by the large-scale velocity let $U=P_su$, $K_s$ be the matrix kernel of $B_s\mathbb P$. It has rapidly decreasing rescaled derivatives on the cover because the multiplier is smooth and supported on an annulus. The equation is
$$
 (\partial_t+U\cdot\nabla)v-\nu\Delta v=R_s,\qquad
 (R_s)_i(x)=-\int \partial_j(K_s)_{ia}(y)
 [u_j(x-y)-U_j(x)][u_a(x-y)-U_a(x)]\,dy .                   \tag{6}
$$
Repeated indices are summed. The expansion is exact. The term with $U_j(x)$ gives transport of $v$, the term with $U_a(x)$ vanishes by incompressibility of $u$, and the constant term integrates to zero. No derivative is put on the coefficients $U(x)$ within the integral. Pressure is included through $K_s$. The same equation holds after projecting a Fourier Galerkin equation provided the annulus is retained.

By (3)–(4), Minkowski and Hölder,
$\|R_s\|_{(p+1)/2}\le C_p s^{-1}D_{p+1}(s,t)^2$.
Multiply (6) by $p|v|^{p-2}v$ and integrate. Transport drops out since $U$ is divergence-free and the viscous term can only decrease the integral. Hence
$$
 \frac{d}{dt}\|v\|_p^p\le C_p s^{-1}D_{p+1}(s,t)^{p+1}.
$$
The band has finitely many Fourier modes and no direct white noise, so this integrated inequality also follows from absolutely continuous band trajectories. For $\mathbb E D_{p+1}^{p+1}$ apply Cauchy–Schwarz to the adjacent even moments followed by (1) of the triangle note. Integrate from 0, take the supremum in time and use stationarity. Finally $\|v\|_\infty^p\le C_p s^{-3}\|v\|_p^p$ by convolution with a smooth cutoff equal to 1 on the band and Hölder. Markov's inequality proves (5). The four powers lost are three from spatial resolution and one from the time derivative of a band. A time-independent snapshot estimate alone would miss the latter.

## 4. From the band event to longitudinal observations

Fix $\eta,\tau$ as in (2). Choose $p$ large enough that $\zeta_p,\zeta_{p+2}$ differ from $S$ by less than $\eta/10$. Then choose $h>0$ with $hp<\eta/10$. Choose a small $0<\epsilon<\epsilon_0$ with $\epsilon(S+4)<\eta/5$. Put
$$
 R=r^{1-\epsilon},\qquad l=2^{-J}R,\qquad
 r^{1+\epsilon}\le l<2r^{1+\epsilon} .
$$
Let $E_r$ be the union of the events in (5) over $s=2^{-i}R$, $0\le i<J$. By (1), (5) and $T\le r^{-\tau}$ the union has probability $O(r^{S-4-\tau-\eta})$. The number of bands is $O(|\log r|)$, absorbed in the slack. Explicitly each time-dependent term is at most $C_p r^{(1-\epsilon)(S-4-3\eta/10)-\tau}$ for sufficiently small $r$. The initial term is smaller in this exponent estimate.

On $E_r^c$, $\sup_t\|P_lu-P_Ru\|_\infty\le\sum_i s^h\le C_h R^h$. Therefore the contribution of the increment of this middle field to the restricted $q$th moment is $O_q(r^{q(1-\epsilon)h})$, which is $o(S_q(r))$ for all large fixed even $q$, since $\zeta_q$ stays bounded. For the other two fields we may discard the event restriction. Equations (3)–(4) and stationarity give
$$
 \mathbb E\,\widehat S_{q,T}\{u-P_lu\}(r)\le C_q S_q(l),\qquad
 \mathbb E\,\widehat S_{q,T}\{P_Ru\}(r)\le C_q(r/R)^q S_q(R).
$$
Relative to $S_q(r)$ these are bounded by constants times $r^{\epsilon\zeta_q+o(1)}$ and $r^{\epsilon(q-\zeta_q)+o(1)}$, respectively. Both go to zero as $0<\zeta_q<q$ at high orders. Applying the elementary $q$th-power bound for a sum of three increments gives (2). The last implication in §1 follows by Markov on $E_r^c$ and the probability of $E_r$.

No regularity beyond the moments and the projected equation was used in this record estimate. It does not establish the scaling hypothesis, exclude a high plateau in an ensemble, or limit the speed of an estimator using other information than such empirical averages.
