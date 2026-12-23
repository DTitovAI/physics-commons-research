# Detectability of a localized pulse after viscous decay in a finite fluctuating fluid

## 1. Experiment

This is a **partial result** for [PC-9553](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9553). Compare the laws of delayed large-scale records of velocity differences. Large separation of individual trajectories need not imply distinguishability. We give a finite-noise exclusion bound, a detection test and a weak-pulse sample law. A [worked nonlinear example](packet.md) transfers a localized high-frequency input into a delayed low mode with a quartic sample scale even for a known pulse sign.

Use a fixed finite, translation-invariant, real Fourier truncation on a 3D torus. Let $P$ be orthogonal projection onto retained mean-zero solenoidal modes, $A=-\Delta$ there and $B(u,v)=P\nabla\cdot(u\otimes v)$ with divergence in the second slot. Project products without aliasing. Use volume averages and orthonormal **real** coordinates. The incompressible isothermal random-stress model is
$$
dU=b_t(U)\,dt+\Sigma\,dW,\quad b_t(U)=-\nu AU-B(U,U)+f_t,\quad
\Sigma=(2\nu\theta A)^{1/2}.
$$
Here $\nu,\theta>0$, $W$ is standard Brownian motion in the retained space, $\theta$ the equilibrium variance per velocity coordinate ($k_BT_{\rm abs}/(\varrho\,{\rm Vol})$ at density $\varrho$), and $f$ bounded and prescribed. The cutoff matters. We take no continuum white-noise limit. Energy conservation of the quadratic drift and localization give global paths for square-integrable starts.

Under the null take $U,U'$ with identical initial velocity and independent thermal noises independent of the start. The alternative adds $a(\cdot-Z_0)$ to the first initial velocity only, with a prescribed solenoidal pulse and independent uniform center $Z_0$. The data $O$ may include the center and any common observation channel applied to the pair from time $s>0$ to a fixed later horizon, for example a series of low-pass differences. There is no direct observation of the first run's perturbed start or early noise. Write $P_0,P_a$ for the laws of $O$. Repetitions are independent pairs with fresh starts from the ensemble. Total variation is $\sup_E|P_a(E)-P_0(E)|$.

## 2. Sufficient condition for indistinguishability

Choose a deterministic continuous piecewise $C^1$ path $q_t$ in the retained space, $q_0=a,\ q_s=0$, zero thereafter. Put
$$
S_2(t,y)=\mathbb E_0\langle|U_t(x+y)-U_t(x)|^2\rangle_x,\qquad
D_t=\dot q_t+\nu A q_t+B(q_t,q_t),
$$
$$
J(q)=\frac{1}{2\nu\theta}\int_0^s
\left[\|A^{-1/2}D_t\|_2^2+
4\langle |q_t(y)|^2 S_2(t,y)\rangle_y\right]dt .
$$
For any delayed record as above, even the whole future pair,
$$
{\rm KL}(P_0\Vert P_a)\le J(q)/2,\qquad
{\rm TV}(P_0^N,P_a^N)\le \min(1,\sqrt{NJ(q)}/2). \tag{1}
$$
Thus with equal priors the best probability of correct classification is at most $1/2+\sqrt{NJ(q)}/4$ capped at one. An uninformative upper bound gives no conclusion. Opposite signs can be mixed by averaging the KL bounds. The reference velocity enters through its increments over the pulse, without charging its absolute sweeping speed.

### Coupling and likelihood

Under the null move the center by $\dot Z_t=U_t(Z_t)$ and set $r_t(x)=q_t(x-Z_t),\ Y=U+r$. This random translation has finite variation. In physical coordinates put
$$
\Theta_t=\Sigma^{-1}[\partial_t r_t+b_t(U_t)-b_t(Y_t)],\qquad
L=\exp\left[-\int_0^s\Theta_t\cdot dW_t-\frac12\int_0^s|\Theta_t|^2dt\right].
$$
Here $\partial_t r$ includes center motion. In coordinates $y=x-Z_t$ the translate of $\Sigma\Theta_t$ is exactly
$$
D_t+P\nabla\cdot(\Delta U_t\otimes q_t+q_t\otimes\Delta U_t),\qquad
\Delta U_t(y)=U_t(Z_t+y)-U_t(Z_t).
$$
The derivative $-U_t(Z_t)\cdot\nabla q_t$ cancels the spatially constant advection. The other constant-vector tensor has zero divergence. Fourier projection commutes with translations.

To prove that $L$ has expectation one, stop at $\sigma_K=\inf\{t:\|U_t\|_2\ge K\}$. The stopped drift is bounded at fixed cutoff. Under the stopped exponential law $W+\int^{\cdot\wedge\sigma_K}\Theta\,dt$ and the unchanged noise of the second run are joint standard Brownian motions by Girsanov, independent of the initial data. Until the stop $Y$ satisfies the original equation with shifted start. Itô's energy balance and bounded forcing give a uniform bound on $\mathbb E\|Y_{s\wedge\sigma_K}\|_2^2$ under these laws. On escape the squared norm is at least $(K-\sup_t\|q_t\|_2)^2$ for large $K$. Hence escape has vanishing probability under the stopped laws. On no escape their densities equal $L$, so monotone convergence gives full mass. The unchanged initial distribution follows also by the martingale property.

Under the changed law $Y,U'$ have the alternative dynamics, and $Y=U$ from $s$ onward. In particular
$$
\frac{dP_a}{dP_0}(O)=\mathbb E_0[L\mid O]. \tag{2}
$$
The channel uses the same independent auxiliary randomness under both laws. Data processing bounds the null-to-alternative divergence by $\mathbb E_0[-\log L]=\tfrac12\mathbb E_0\int|\Theta|^2dt$. For each null velocity path the map of $Z_0$ to $Z_t$ preserves volume. Conditional on this path the translated increment has center mean zero. The cross term with deterministic $D_t$ vanishes in the expected squared cost. Fourier projection gives $\|A^{-1/2}P\nabla\cdot F\|_2\le\|F\|_2$ for the Frobenius norm. The two tensors contribute at most $4\langle |q_t|^2 S_2\rangle$. This proves the KL claim. Independence and Pinsker give (1). Fixed centers in inhomogeneous flows require their actual cost.

### An explicit choice

Suppose $S_2(t,y)\le S_*(y)$ until the first observation at $s_0$. For example use $|y|^2\sup_t\mathbb E_0\|\nabla U_t\|_2^2$ with a shortest periodic representative. Join at any $s\le s_0$ with $q=(1-t/s)a$. Put $F=B(a,a)$,
$$
C=\|A^{-1/2}a\|_2^2,\qquad
K=\frac{\nu^2}{3}\|\nabla a\|_2^2+\frac15\|A^{-1/2}F\|_2^2+
\frac43\langle |a|^2 S_*\rangle .
$$
Integration and $\langle a\cdot F\rangle=0$ give
$$
J(q)\le \frac{C/s+Ks-\nu\|a\|_2^2-\frac23\langle A^{-1}a\cdot F\rangle}{2\nu\theta}.
$$
Use $s=\min(s_0,\sqrt{C/K})$ for a nonzero pulse. This version needs only pulse properties, a reference-flow statistic, thermal intensity and sample count.

## 3. A test in the other direction

For an event $E$ in the **observable** record only, (2) gives, for each finite $M\ge1$,
$$
P_a(E)-P_0(E)\ge\mathbb E_0[(\min(L,M)-1){\bf1}_E].
$$
With $m$ independent null calibration paths and exact integrals, the empirical mean on the right minus $M\sqrt{\log(1/\beta)/(2m)}$ is a lower confidence bound with failure probability at most $\beta$ by Hoeffding. Fix the event and cap before calibration. If the true gap is at least $d>0$ and $P_0(E)$ is known, threshold the observed frequency halfway between $P_0(E)$ and $P_0(E)+d$ in fresh samples. Each error is at most $\exp(-Nd^2/2)$. For an uncertain baseline use separately valid probability intervals and a positive gap between the intervals. Discretization of stochastic integrals needs additional error control. This prescription makes no claim of simulated turbulent data.

## 4. Weak pulses and independent repetitions

Fix the cutoff, delay, noise strength and channel. Assume the start has an exponential moment of a small positive multiple of $\|U_0\|_2^2$. For pulse $\delta a$ use $\delta q$, so $\Theta_\delta=\delta H_1+\delta^2 H_2$ with center trajectory unchanged under the null. Here $H_2$ is the translated $\Sigma^{-1}B(q,q)$ and $H_1$ collects the other terms. Put $M_i=\int H_i\cdot dW$, $V_1=\int |H_1|^2dt$ over the joining interval. The first two observable density coefficients are
$$
h_1=-\mathbb E_0[M_1\mid O],\quad
h_2=\mathbb E_0[(M_1^2-V_1)/2-M_2\mid O]. \tag{3}
$$
An independently randomized, unobserved equiprobable sign cancels $h_1$ on mixing. A sign chosen once for all trials is a different experiment. Even for a known sign a coarse channel can annihilate $h_1$.

For every fixed finite $p\ge1$ the likelihood expansion through second order has remainder $O_{L^p}(|\delta|^3)$. Indeed $\sup_{t\le s}\|U_t\|^2$ has a small exponential moment. Apply Itô to $\exp(\kappa\|U_t\|^2-Ct)$ with $\kappa$ small. Viscosity absorbs forcing by Young's inequality and the quadratic variation term by $\|\Sigma^*U\|^2=2\nu\theta\|\nabla U\|^2$. Choose $C$ for the bounded remainder. Stopping and the nonnegative supermartingale maximal bound give the claim with a smaller exponent. At fixed cutoff $\int(|H_1|^2+|H_2|^2)dt$ is bounded by a constant times $1+\sup\|U\|^2$. Each $M_i$ has a small two-sided exponential moment by Cauchy–Schwarz applied to the square root of the stochastic exponential with integrand $\pm2cH_i$ times $\exp(c^2\int|H_i|^2dt)$, for small $c$. These bounds control the Taylor remainder of the exponential for sufficiently small $|\delta|$ depending on $p$. Conditional expectation contracts $L^p$.

Let $r=1$ if $h_1$ has positive variance, or $r=2$ if the first term vanishes and $h_2$ has positive variance. Write $I=\mathbb E_0 h_r^2$. For $N$ independent repetitions, as $\delta\to0$, the optimal equal-prior error tends to
$$
\begin{cases}
1/2,&N\delta^{2r}\longrightarrow 0,\\
\Phi(-\sqrt{cI}/2),&N\delta^{2r}\longrightarrow c\in(0,\infty),\\
0,&N\delta^{2r}\longrightarrow\infty ,
\end{cases} \tag{4}
$$
where $\Phi$ is the standard Gaussian distribution function. If both coefficients vanish, these orders alone give no positive detection result.

For a proof let the observable density be $1+x$. Then $\mathbb E_0 x=0$, $x/\delta^r\to h_r$ in $L^4$, and
$1-\mathbb E_0\sqrt{1+x}=\tfrac12\mathbb E_0[x^2/(1+\sqrt{1+x})^2]\sim I\delta^{2r}/8$ by uniform integrability. Affinities multiply, and for affinity $a_N$ total variation lies between $1-a_N$ and $\sqrt{1-a_N^2}$ by the minimum bound and Cauchy–Schwarz. In the middle regime the probability that any $|x_i|>1/2$ is $O(N\delta^{4r})$. On its complement the total cubic remainder of $\sum\log(1+x_i)$ goes to zero in probability by the third moment. The second-power sum tends to $cI$ by the fourth moment bound and the linear sum tends in law to a centered Gaussian of variance $cI$ by Lyapunov's criterion. Integrating half the minimum of one and the exponential of the resulting log likelihood under the null gives the middle line.

## 5. Normalization and scope

For a scalar Stokes mode with rate $\gamma=\nu |k|^2$, observing a delayed signed difference gives a Gaussian shift in standard deviation units equal to $\delta m$, where $m=a_k/\sqrt{2\theta(e^{2\gamma s}-1)}$. Its known-sign coefficient is $mZ$ for standard normal $Z$, and its hidden-sign second coefficient is $m^2(Z^2-1)/2$. In the linear case at a fixed center with no advection the path $q_t=a_k\sinh(\gamma(s-t))/\sinh(\gamma s)$ has drift cost $a_k^2/[\theta(e^{2\gamma s}-1)]$ at unit amplitude, twice $m^2$. A difference adds the second replica's variance. A single-run cost need not equal the information in a difference.

See [packet.md](packet.md) for a nonlinear example and [review.md](review.md) for prior work and limits. These assumptions do not identify the observed scores for a specified laboratory Reynolds number. A separation floor in one simulation does not give those scores. Neither an onset of detection for arbitrary molecular fluids nor a universal irreversible thermal cutoff follows.
