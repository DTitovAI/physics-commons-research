# The lower-energy threshold is reached in finite mean at every finite height

Denis Titov · Independent researcher · 12 December 2026  
[Physics Commons PC‑2719](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2719) · Mathematical argument

## 1. Experiment and theorem

Use the periodic $L\times L\times H$ box and normalized volume. Fix viscosity $\nu>0$, zero mean and no large-scale drag. Let $A=-\Delta$ on mean-zero solenoidal fields, $\mathbb P$ the Leray projector and $B(u,v)=\mathbb P[(u\cdot\nabla)v]$. The forcing is additive,

$$
 du+[\nu Au+B(u,u)]\,dt=G\,dW_t,\qquad G e_i=g_i.
$$

The $g_i$ are fixed smooth finite Fourier sums, horizontal and independent of height, in a prescribed forcing band, and $W$ is a finite vector of standard independent Brownian motions relative to the solution filtration. Degeneracy is allowed. In particular this covers the additive white-in-time realization with just the two axial wavevector pairs at the injection wavenumber. A discrete fixed-power drive, feedback or a prescribed discrete sequence of phase kicks needs a separate check of the noise support and energy budget.

For the diagnostic take
$$
 X(u)=\tfrac12\|P_{\rm lo}u\|_2^2.
$$
Here $P_{\rm lo}$ retains the two horizontal components at $k_z=0$ and $0<|k_h|\le\sqrt 2\, (2\pi/L)$, as in [de Wit, van Kan and Alexakis, (2.2)](https://arxiv.org/pdf/2201.00278). Any fixed orthogonal finite-mode projection works for the downward result. Use levels $0<a<b$ in the chosen units, and start high for decay. Let $\tau_-$ be the time to $X\le a$. More generally require a whole interval of any prescribed length $d\ge0$ in $X\le a$ and take its **completion** time. For upward passage exchange this with $X\ge b$. For the crossing convention one may use strict inequalities because the successful trials have slack. The thresholds may depend on height if $a$ is bounded below by a positive constant and $b$ bounded above on the range being considered.

**Theorem.** For each $H_*<\infty$ there are $C,\lambda>0$ such that for all $0<H\le H_*$,

$$
 \Pr(\tau_->t)\le C(1+\mathbb E\|u(0)\|_2^2)e^{-\lambda t}.             \tag{1}
$$

This holds for every starting law of finite expected energy with future Brownian increments independent of the present. It holds for solenoidal Fourier Galerkin dynamics retaining the forced modes, with constants independent of the truncation, and for the energy solutions specified below. In particular the mean cannot diverge on approach to any finite positive height from either side for uniformly energy-bounded starts. An arbitrarily long but fixed dwell time can be included. The constants can be extremely unfavorable at high Reynolds number. There is no assertion of a precise exponential law.

**Solution convention.** In the PDE statement take adapted weakly continuous energy solutions, with the conditional mean energy inequality and the pathwise energy inequality after subtracting the integrated smooth noise, starting at zero and at almost every deterministic restart time. Here are the exact requirements. With $V=\|u\|_2^2$, $Q=\sum_i\|g_i\|_2^2$, $\mu=(2\pi/\max(L,H_*))^2$, $\alpha=\nu\mu$, for admissible starts $s$ and later deterministic times we use

$$
 \mathbb E[V(s+t)\mid\mathcal F_s]\le e^{-2\alpha t}V(s)+D,
 \qquad D=Q/(2\alpha).                                           \tag{2}
$$

For $z(t)=G(W_{s+t}-W_s)$ we use the energy inequality for $v=u(s+\cdot)-z$ in the equation
$$
 \partial_t v+\nu Av+B(v+z,v+z)=-\nu Az.                          \tag{3}
$$
As usual the dissipative inequality on subintervals is understood in the distributional sense with the energy bound from the chosen start. Weak continuity extends upper bounds to exceptional end times. If only almost every start is admissible, choose a common trial length outside a null set so that all positive integer multiples are admissible. Equivalently start the grid at an admissible deterministic offset and use (2) from zero. Neither a strong Markov selection nor pathwise uniqueness in three dimensions is required.

For Galerkin solutions, Itô's formula gives drift $-2\nu\|\nabla u\|_2^2+Q$ for $V$. Multiplying by the exponential Poincaré factor and taking conditional expectations gives (2). Subtracting $z$ gives (3) with projected convection and exact energy equality. In the PDE, (2) follows in the same way from the conditional energy supermartingale inequality. The shifted inequality also follows by subtracting the smooth finite-mode cross test $\langle u,z\rangle$ from the stochastic energy inequality and adding $\|z\|_2^2/2$ via the Itô product rule. Equations (2) and (3) specify the scope if a weaker notion of stochastic solution is used. The bound on hitting also passes directly to weak limits of continuous low-mode path laws with uniform initial energy by using a stricter inner threshold, as explained below.

## 2. A quiet interval that works for every admissible state in a ball

Let $\|z\|_*\le\delta$ mean the sum of $\|z\|_2,\|\nabla z\|_\infty,\|Az\|_2$ is at most $\delta$, using operator norm for matrices. Assume this throughout a time interval. From (3), solenoidality, Poincaré and $|\langle B(u,z),v\rangle|\le\delta\|u\|_2\|v\|_2$ we get

$$
 \tfrac12(\|v\|_2^2)' +\alpha\|v\|_2^2
 \le \delta\|v\|_2^2+(\nu+\delta)\delta\|v\|_2 .
$$

For $\delta\le\min(1,\alpha/4)$, Young's inequality gives
$$
 \|v(t)\|_2^2\le e^{-\alpha t} V(s)
             +\frac{2(\nu+1)^2}{\alpha^2}\delta^2 .                \tag{4}
$$

Choose a squared-radius $R>2D$, and then $\delta>0$ small and $t_0$ large so that from every $V(s)\le R$ the upper bound
$$
 \|u(s+t)\|_2\le e^{-\alpha t/2}\sqrt R+
                 \left(1+\sqrt2(\nu+1)/\alpha\right)\delta
$$
is strictly smaller than $\sqrt{2a}$ throughout $[t_0,t_0+d]$. Take a block of length $T\ge t_0+d$ with $e^{-2\alpha T}\le1/2$. All quantities are uniform in height in the stated range. Norms of the lifted horizontal $g_i$ do not acquire height factors.

The conditional probability of a quiet block is at least $p>0$. Indeed ask each Brownian component to stay within $\eta=\delta/(1+\sum_i\|g_i\|_*)$ of its starting point for time $T$. For one component the probability is at least $\exp[-\pi^2T/(8\eta^2)]$. Stop $e^{\pi^2t/(8\eta^2)}\cos(\pi W_t/(2\eta))$ at exit from the interval and use the bound by one on the surviving cosine. Multiply the lower bounds for independent components. This makes no assertion that the time derivative of Brownian motion is small.

## 3. Trials from unbounded initial energies

The following argument is also used for build-up. Suppose a prescribed trial is successful with conditional probability at least $p>0$ from $V(s)\le R$ and completes within $T$, with $A_0=e^{-2\alpha T}\le1/2$. Set
$$
 c=\frac{p}{2(1+A_0 R+D)},\quad
 \rho=\max\left(1-p/2,\ 1-\frac{c((1-A_0)R-D)}{1+cR}\right)<1 .
$$
On $V(s)\le R$, the conditional expectation of $(1+cV(s+T))$ times the indicator of trial failure is bounded by $1-p+c(A_0R+D)\le1-p/2$. Outside the ball drop the failure indicator and use (2). The ratio $(1+c(A_0 V+D))/(1+cV)$ decreases in $V$, so it is at most the second entry in the maximum. Hence in both cases the conditional expectation is at most $\rho(1+cV(s))$.

Iteration gives
$$
 \Pr(\tau>nT)\le(1+c\,\mathbb E V(0))\rho^n,\qquad
 \mathbb E\tau\le T(1+c\,\mathbb E V(0))/(1-\rho).                \tag{5}
$$
Indeed the event of no passage is contained in failure of every trial. One may take deterministic block tests, including successes defined by the observed diagnostic alone. The calculation only conditions at deterministic times. For admissible times chosen in a compact interval of block lengths above the required minimum, use the longest time for the probability bound and $1/2$ for $A_0$. This proves (1).

For limit laws on continuous paths of the low modes on $[0,nT]$, existence of a complete interval of length $d$ on which $X\le a/2$ is closed in the uniform topology by compactness of candidate starting times. Its probability in the limit is at least the limsup of its probabilities before passage to the limit. Use (5) for the stricter threshold and the same argument with $2b$ for build-up when applicable.

## 4. Physical meaning

A noise history that stays quiet long enough always allows friction from **viscosity alone** to remove the low-mode energy. This establishes finiteness for the operational decay threshold in the additive model. The quiet episode can reduce all motions together. A small value of $X$ need not mean that three-dimensional fluctuations are strong. A different target that explicitly requires such fluctuations, starting from a two-dimensional invariant law, can be inaccessible. Fixed viscosity, finite horizontal size, positive threshold and the small-ball support property are essential to the conclusion. There is no height-uniform inference as the box width grows or viscosity goes to zero.
