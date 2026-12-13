# Boundary invasion and uniqueness in the multi-mode resonant chain

Denis Titov · Independent researcher · [PC-2818](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2818)

## Results

Use exactly the chain and baths in the question, with independent standard driving Brownian motions. Write $S=\sum I_j$. For every finite $n\ge4$, both temperatures positive, every $\gamma>0$ and every allowed $g$, the following hold.

1. On strictly positive actions every positive-time transition law is equivalent to volume. There is at most one invariant probability. If there is one, it is equivalent to volume and the laws from every initial point converge to it in total variation.
2. Retain the phase coordinates at zero actions. In any stationary regime with finite mean $S$ on a fixed boundary stratum, the leftmost zero interior action has a **strictly positive** mean transverse logarithmic growth rate. The same holds for the rightmost one. The other zero actions need not have this property.
3. From one deterministic positive initial point let $\mu_t=t^{-1}\int_0^t P_s(x,\cdot)\,ds$. It suffices to find $t_j\uparrow\infty$ with
$$
 \lim_{K\to\infty}\sup_j\int S\,{\bf1}_{S>K}\,d\mu_{t_j}=0. \tag{1}
$$
Then an invariant probability exists in the positive sector. No inverse-action estimate on the interior modes is needed. In particular, a uniform bound along this sequence on the occupation moment of order $1+\delta$ of the **sum of the unthermostatted actions alone**, for any $\delta>0$, suffices.

This is a partial answer. The remaining estimate (1) is an upper-tail problem. We do not derive it from a high bath temperature or assume that it follows from controllability.

## 1. Coordinates and lifetime

Use absolute doubled angles $\alpha_j$ modulo $2\pi$ after subtracting the common angular speed $2S$. Assign the independent angular noises to the two endpoints, reversing a noise sign if required. Taking consecutive differences gives the law in the question. Put $j\sim k$ for adjacent indices. Hamilton's equations give
$$
 r_j=2\sum_{k\sim j} I_k\sin(\alpha_j-\alpha_k),\qquad
 b_j=-I_j+2\sum_{k\sim j} I_k\cos(\alpha_j-\alpha_k).
$$
The drifts are $I_j r_j,b_j$. At $j=1,n$ add $\gamma(T_j-I_j^3-2I_jI_k)$ to the first drift and use noise coefficients $c_j\sqrt{I_j}$ and $\sqrt\gamma g(I_k)$ respectively, with $c_j^2=\gamma T_j/2$. The phases and rates here use the doubled-angle normalization, consistent with [Hani, Li, Nahmod and Staffilani, (1.6)–(1.8)](https://arxiv.org/pdf/2505.16018).

Work on the extended space with $I_1,I_n>0$, all interior actions nonnegative, and all absolute phases retained. For positive interior actions use $d\log I_j=r_j\,dt$. Zero interior actions stay zero. Pairwise cancellation gives
$$
 LS=\gamma(T_1+T_n-I_1^3-I_n^3-2I_1I_2-2I_n I_{n-1}).
 \tag{2}
$$
On $S\le M$ the generator of $I_j^{-a}$ for a bath has singular term
$-a\gamma T_j(3-a) I_j^{-a-1}/4$ and remaining terms bounded above by $C_{M,a}I_j^{-a}$. Take $0<a<3$. Stop at $S=M$ and at a lower bath cutoff. Gronwall's inequality removes the lower cutoff, then (2) removes the upper one. Local uniqueness and continuous dependence up to these cutoffs give a conservative Feller evolution (continuity on bounded continuous functions), also at interior zeros. The bounds on exiting the cutoffs are uniform for starting points near any given point of this extended space.

By stopping and Fatou,
$$
 \mathbb E S(t)\le S(0)+\gamma(T_1+T_n)t,\qquad
 \int (I_1^3+I_n^3+2I_1 I_2+2I_n I_{n-1})\,d\mu_t
 \le T_1+T_n+S(0)/(\gamma t).                         \tag{3}
$$
We will also need tightness away from zero for the baths. For $j$ an endpoint,
$$
 L\log I_j=r_j-2\gamma I_k-\gamma I_j^2+\frac{3\gamma T_j}{4I_j}.
$$
Stop as above, bound the expected terminal logarithm by $\log(S(0)+\gamma(T_1+T_n)t)$ by Jensen, and use $|r_j|\le2I_k$. Nonnegative time integrals pass to the limit by monotone convergence. Under (1) and (3) this bounds $\int I_j^{-1}\,d\mu_{t_l}$ uniformly for $j=1,n$.

## 2. A randomization lemma

Here are the two uses of noise that are needed below. The proof in [control.md](control.md) uses only continuous-path changes of variables, finite-dimensional Gaussian coordinates and deterministic steering.

* In the positive sector the transition at every $t>0$ for the absolute process is equivalent to volume. Its projection has the same property for the relative process. Part 1 of the result then follows by applying [Doob's theorem in discrete time](https://arxiv.org/abs/1407.8353) to the unit skeleton and using contraction for the remaining fractional time. In particular any invariant law is ergodic.
* On a stratum with first zero at $i$, let $m=i-1$. The block $1,\ldots,m$ is autonomous with only its left bath. All active sites to the right evolve independently of this block for fixed initial data. Conditional on their paths, the endpoint of the left block together with $\alpha_i(t)$ has a density for each deterministic starting state. For the left block alone, every prescribed smooth last-site path matching the required endpoint jets can be approximated, with the same block endpoints, by a controllable path. Its final block state is a submersion of the noise. A precise almost-everywhere consequence is given in that appendix.

## 3. Invasion on the boundary

Take an invariant measure of finite first moment on a fixed stratum. An invariant measure in differences lifts by adjoining a uniform global rotation, since the absolute dynamics commute with simultaneous rotation. Write $X$ for all active actions and absolute phases. This is an autonomous process. The first missing phase $y=\alpha_i$ solves the random ODE
$$
 \dot y=2 I_m\cos(y-\alpha_m)+2 I_{i+1}\cos(y-\alpha_{i+1}).
$$
A zero neighbor contributes zero. For a fixed active path the time-one circle map $F$ is a diffeomorphism and
$$
 \log F'(y_0)=-\int_0^1 r_i(s)\,ds.                    \tag{4}
$$
This identity relies on the vanishing of $I_i$ itself. No active trajectory depends on $y_0$. By the second randomization statement and stationarity, the conditional law $\nu_X$ of $y$ has a density $\rho_X$ with respect to normalized angle. Indeed condition also on the initial state and the right driving path, use the joint density on the left and the circle, and then disintegrate the mixture.

Given the initial active point and its future driving paths, $y_1$ has law $F_\#\nu_{X_0}$. Its mixture conditional on $X_1$ is $\nu_{X_1}$. Consequently, for almost every such history $F_\#\nu_{X_0}\ll\nu_{X_1}$, since both have angle densities and the expected mass on $\{\rho_{X_1}=0\}$ vanishes. The log likelihood at the actually sampled final angle is
$$
 Z=\log\rho_{X_0}(y_0)-\log\rho_{X_1}(y_1)-\log F'(y_0).
$$
The negative part of $Z$ has expectation at most $1/e$ by $-s\log s\le1/e$ for $0<s\le1$, conditionally as well. The last term is integrable by (4). The first two logarithms are finite almost surely and identically distributed. Their difference thus has integrable negative part and mean zero. To see this, truncate both at the same two levels $\pm M$. For nested levels the positive and negative parts of the truncated difference increase to the respective parts of the difference, and their expectations agree. No finite differential entropy assumption is required. Therefore
$$
 \int r_i\,d\mu=\mathbb E Z
 =\mathbb E\,{\rm KL}(F_\#\nu_{X_0}\,\|\,\nu_{X_1})\ge0.        \tag{5}
$$

Suppose equality holds. For almost every fixed initial active state and right noise path the identity
$$
 F_\#\nu_{X_0}=\nu_{X_1}                                  \tag{6}
$$
holds for almost all left noise paths. Fix one such slice. By the endpoint comparison in [control.md](control.md), any two smooth controlled left paths from this starting point to the **same** terminal left state give the same pushforward of $\nu_{X_0}$. This conclusion does not evaluate a merely measurable kernel along an exceptional path.

Hold the terminal left state fixed, for example at the starting state. Approximate a path on which the last left action is negligible in time integral. The resulting circle map tends uniformly to the right-neighbor evolution $R$ alone. Next insert at the start a short positive pulse of last left action of integral $a>0$ with phase $\theta$. Its limiting map is $R\circ K_{a,\theta}$, where $K_{a,\theta}$ is the time-$a$ flow of $\dot y=2\cos(y-\theta)$. The approximation is justified in the appendix. As $R$ is invertible, (6) forces invariance of $\nu_{X_0}$ under $K_{a,0}$. This is impossible for a density. Indeed $\sin y$ increases strictly along this flow away from its two fixed points. Thus (5) is strictly positive. Reflection gives the rightmost case.

## 4. Removing all boundary mass

Use the time averages on the extended space, starting with any lift of the given positive point. Condition (1), the endpoint bounds and compact angles give tightness. Every weak limit $\mu$ along a convergent subsequence is invariant by the Feller property and time averaging. It has finite mean $S$. Each $r_i$ has at most linear growth, so (1) gives convergence of its integrals. For every interior index,
$$
 \int r_i\,d\mu=\lim_j\frac{\mathbb E\log I_i(t_j)-\log I_i(0)}{t_j}
 \le\limsup_j \frac{\log(S(0)+\gamma(T_1+T_n)t_j)-\log I_i(0)}{t_j}=0 .
$$
The finite-time logarithms are integrable by (3) and the log-action identity.

If any interior coordinate has positive probability of vanishing, choose the smallest such index $i$. The finitely many zero patterns are invariant, hence conditioning on each pattern of positive mass gives another invariant probability. On patterns where $I_i>0$, stationarity of $\log I_i$ and integrability of its increment give zero mean $r_i$ by the same truncation argument as above. On every pattern where $I_i=0$, it is the first zero almost surely. Section 3 gives a strictly positive mean. This contradicts the preceding inequality. Thus the limit is entirely in the positive sector. Projection and Section 2 finish the proof.

The persistence step is related to [Benaïm's framework](https://arxiv.org/abs/1806.08450). Here one need not find a common strictly positive weighted sum on all zero patterns. The first index with boundary mass is selected **after** taking an invariant limit. The key additional input is (5) with strictness, for a phase that remains defined at zero action.
