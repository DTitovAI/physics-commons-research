# A shrinking mixing window on lattice balls, including scheduled additions

## 1. What is proved

Let $V=\{x\in\mathbb{Z}^d:|x|<R\}$, $N=|V|$, $d\ge2$, and fix the finite positive sleep rate of PC-7381. Write $\rho=\zeta_c(d,\lambda)$ and
$\eta=(\log R)^{-1/(3d+6)}$.
Let $P$ be the simple random walk matrix killed on exit, $G=(I-P)^{-1}$, $h=G\mathbf{1}$. At each step insert a particle, independently of the walks and independently across steps, with any prescribed laws $\mu_1,\ldots,\mu_n$. These may be different, including point masses. Write $b=\sum_i\mu_i$ as a column and put
$$
 F_n=\min_{x\in V}\frac{(Gb)(x)}{h(x)}.
$$
Use $D_\sigma(n)$ for the total variation distance from the common stationary law $\pi_V$ of the uniform chain after this schedule from stable state $\sigma$, and $D_*$ for its maximum.

**Theorem.** For any $0<a<1$, there are constants $C,c>0$ such that for all sufficiently large $R$, uniformly in the schedule and horizon,
$$
\begin{split}
 F_n\le\rho-C\eta &\quad\Longrightarrow\quad
 D_{\varnothing}(n)\ge 1-\exp(-R^{d-a}),\\
 F_n\ge\rho+C\eta &\quad\Longrightarrow\quad
 D_*(n)\le\exp(-c\eta^2 R),\\
 \pi_V\{\big|\,|s|/N-\rho\big|>C\eta\}&\le\exp(-R^{d-a}).
\end{split} \tag{1}
$$
Here $|s|$ counts sleepers. In particular uniform drive gives $F_n=n/N$ and, for each fixed $0<\varepsilon<1$,
$$
 t_{\rm mix}(R,\varepsilon)=\rho N+O(N(\log R)^{-1/(3d+6)}).
$$
We have $0<\rho<1$ [R, Theorem 7.1 and AFG, Theorem 1.1]. The width is an upper bound. No sharp profile is asserted.

**Priority and dependency.** Shmalo [B, Theorem 1] gives the fixed-tolerance ball cutoff assuming the stationary cube limit, and [D, Theorem 2 and Corollary 3] gives its Green-ratio extension to a common addition law. The hypothesis is stated in [S1, Theorem 1]. Thus we claim no priority for the center or qualitative limit. Our additions are the explicit shrinking band, its error bounds and a criterion for nonidentical or deterministic schedules. We use the companion proof [Q, §§2–4] for the quantitative stationary concentration on cubes and balls, including the third line of (1). Only the stationary part is needed. The companion is included as stationary-input.md with the same proof text as the PC-12562 submission. The argument here uses the early test and stack shift of [D, §6] with quantitative smoothing at a macroscopic time. It does not assume the qualitative preprints have been independently verified.

## 2. Killed occupations smoothed by a free continuation

Put $r_x=1+R-|x|$, $g_x=G(x,x)$. Uniformly in $x$,
$$
 cRr_x\le h(x)\le CRr_x,\qquad g_x\le Cr_x,\qquad
 \mathbb{E}_x\min(T,\tau)\le C r_x\sqrt T. \tag{2}
$$
In the last estimate use the rate-one continuous-time walk with exit time $\tau$. We recall the argument of [B, Lemma 3]. Stop the discrete martingale $|X_j|^2-j$ at exit. The expression for $h$ lies between $R^2-|x|^2$ and $(R+1)^2-|x|^2$. Within distance one of the sphere, first take a step toward the origin along a largest coordinate with probability at least $1/(2d)$ to get the lower bound. A path outward along a largest coordinate leaves in at most $C r_x$ steps. Telescope $w(y)=G(x,y)$, extended by zero off $V$, on this path and use Cauchy–Schwarz. The sum of squared differences over all unoriented edges is $2d\langle w,(I-P)w\rangle=2d g_x$. This gives $g_x^2\le C r_x g_x$.

Project the displacement of a free continuous-time walk onto the outward unit vector at $x$ (any at zero). The projection is a martingale with jumps at most one and variance rate $1/d$. For $t\ge r_x^2$ stop at first exit from $(-\sqrt t,r_x)$. Its expected exit time is at most $d(\sqrt t+1)(r_x+1)$ by the squared martingale at bounded stops, using that a centered variable in $[-A,B]$ has second moment at most $AB$. Lower exit probability is at most $(r_x+1)/\sqrt t$. Survival in the ball to $t$ requires lower exit or no exit of the projection by $t$. Markov and integration give (2).

Let $k_T$ be the free rate-one kernel at time $T=(\eta R)^2$. With $\widetilde w=w*k_T$, we have
$$
 \|\widetilde w-w\|_1\le 2\mathbb{E}_x\min(T,\tau)\le C\eta h(x),\quad
 \|\widetilde w\|_\infty\le C h(x)T^{-d/2},\quad
 \|\widetilde w(\cdot+e)-\widetilde w\|_1\le C h(x)/\sqrt T \tag{3}
$$
for coordinate unit steps $e$. For the first bound write $w$ as expected occupation up to death. Continuing the same walk freely after death, the convolution is expected occupation during $[T,\tau+T]$, because at each deterministic $s$ the event $s<\tau$ is known before the fresh length-$T$ increment. The two time intervals differ by length $2\min(T,\tau)$. The estimate hence retains the boundary factor in (2). The free kernel is a product of one-dimensional kernels. Each has maximum $O(T^{-1/2})$ by Fourier inversion with multiplier $\exp(-(T/d)(1-\cos\theta))$. Its mass function is symmetric and decreasing away from zero. Indeed approximate by many steps with masses $(q,1-2q,q)$, $q=T/(2dm)$ for $m$ steps large. These laws are mixtures of centered discrete uniforms, whose convolutions are symmetric unimodal by counting. Pass to the limit. The one-step translation distance in $\ell^1$ is twice the peak. This gives the remaining estimates.

Choose $A=C_0 h(x)T^{-d/2}$ with $C_0$ large enough to bound the peak in (3). Let $v=\min(w,A)$, $f=v/A$. Then
$$
 0\le f\le1,\quad Pf\le f,\quad
 \|w-v\|_1\le C\eta h(x),\quad h(x)/A\asymp(\eta R)^d. \tag{4}
$$
Indeed $w$ is superharmonic on $V$ and clipping is increasing and concave. Above $A$, the clipped-off excess is bounded by the smoothing error.

## 3. A simultaneous stationary estimate

For a sample $s\sim\pi_V$ we claim that except with probability at most $\exp(-2R^{d-a})$, simultaneously for all $x$,
$$
 |\langle w,s-\rho\mathbf{1}\rangle|+
 |\langle v,s-\rho\mathbf{1}\rangle|\le C_1\eta h(x). \tag{5}
$$

Tile the lattice by side $\ell=\lfloor R^{1-a/(4d)}\rfloor$ cubes. In every full tile contained in $V$ the stationary sample has mass within $C\eta\ell^d$ of $\rho\ell^d$ except with the stated probability. For this assertion sample by stabilizing one active everywhere. Total jumps are at most $R^{d+4}$ except with probability $\exp(-cR^{d+2})$ by routing to exit and the exponential lifetime tail on scale $R^2$ from (2). For each tile sum over the at most $\exp(C\ell^{d-1}\log R)$ possible incoming vectors on its inner boundary under this cap. For a fixed vector, batching with one active per site gives the isolated stationary law and the true vector is among the trials [Q, §2]. By [Q, (1)] at parameter $a/4$ the failure per vector is at most $\exp(-\ell^{d-a/4})$ with tolerance $O(\eta)$. This dominates both the entropy and the target exponent after summing over tiles since $(1-a/(4d))(d-a/4)>d-a$. There is no conditional independence assumption about arrivals.

Replace $\widetilde w$ on each full tile by its mean. The total absolute change is at most $C\ell h(x)/\sqrt T$ by (3) and the discrete $\ell^1$ Poincaré bound (average endpoint differences along coordinate paths). Incomplete tiles inside the ball contain at most $C\ell R^{d-1}$ sites by the shell volume bound, so their weight is at most $C h(x)\ell R^{d-1}T^{-d/2}$. Both errors are $o(\eta h(x))$. The means on full tiles are nonnegative with total weight at most $h(x)$. The tile event now proves (5) for the smoothed weights and (3),(4) transfer it to both required weights.

## 4. Early and late tests

**Early.** Choose a minimizing site $x$ and its clipped test $f$. During legal stabilization from the batch of additions from empty, the product of $1+\theta f$ over all particles, including sleepers, is a bounded supermartingale for $\theta>0$ by (4), with sink factor one. At time zero its expectation is $\prod_i(1+\theta\langle\mu_i,f\rangle)$ by independence. Calling the terminal bits $s'$, we obtain
$$
 \mathbb{E}\exp\{\log(1+\theta)\langle f,s'\rangle\}
 \le \exp(\theta\langle b,f\rangle)
 \le \exp\{\theta F_n h(x)/A\}.
$$
The first inequality uses $\log(1+\theta z)\ge z\log(1+\theta)$ on $[0,1]$. By (4),(5), a stationary sample has test value at least $(\rho-C_2\eta)h(x)/A$ on the good event. Take the threshold $(\rho-(C_2+1)\eta)h(x)/A$. If $F_n\le\rho-(C_2+3)\eta$, the driven sample exceeds this threshold with probability at most $\exp(-c\eta^2 h(x)/A)$ by choosing $\theta=\eta$ and using $\log(1+\eta)\ge\eta-\eta^2/2$. This cost and the error in (5) give the early bound in (1).

**Late coupling.** Here is the finite comparison of [B, Lemma 2] in a form for any random batch $m$ independent of the stacks. On the same stacks let $u,s$ be jumps and final bits from $\mathbf{1}+m$, and $v_0$ the jumps routing $\mathbf{1}$ to exit ignoring sleep. We have
$$
 D_*(n)\le2\Pr(\exists x:\ u(x)\le v_0(x)). \tag{6}
$$
For completeness, shift every site's arrows and bits past the $v_0$ used jumps, setting bit zero to zero as usual. The unused arrays are fresh because the routing only revealed used arrows. With $I$ the arrow arrival operator of [Q, §2], $v_0=\mathbf{1}+I(v_0)$. Let $r$ be the least counts for $m$ on the shifted arrays. The vector $v_0+r$ is a supersolution for $\mathbf{1}+m$ on the original arrays. At a site with positive shifted input $j$ the response on input $v_0(x)+j$ is exactly the shifted response plus $v_0(x)$, and for $j=0$ it is at most $v_0(x)$. Thus $u\le v_0+r$. On strict success $u>v_0$ everywhere, subtracting $v_0$ yields a shifted fixed point, hence $u=v_0+r$ with identical final bits. The law of $s$ is stationary even conditional on $m$. This bounds distance from empty by the failure probability.

On success $r$ is positive everywhere. For initial sleepers $\sigma$ on the shifted arrays the local response to zero active input is zero. For positive active input it is the all-active response including the initial occupant. This response lies between the ones for empty and for the added active vector $\sigma$, so the counts are at least $r$. Every site therefore receives positive active input, and the sleeper solution is also a solution with those extras active. By minimality and the ordering, counts and terminal bits agree. The law with active extras is obtained by applying the fixed additions $\sigma$ after the batch, preserving stationarity and contracting distance. The triangle inequality yields (6).

**Late probability.** Fix $x$ and put $l=(Gb)(x)$, $h=h(x)$, $g=g_x$. In marginal law $v_0(x)$ counts full-walk departures at $x$ with mean $h$. Also $u(x)=Z_0-Z_1$ in the labeled representation, where $Z_0$ is the full occupation at $x$ of walks from the baseline and the additions, with mean $h+l$. The unused occupation $Z_1$ has conditional mean $(Gs)(x)$ given the stabilization history. Each of these three estimates uses independent walks in its respective marginal or conditional calculation. We do not identify the paths of the three calculations in the common-stack coupling.

For such a sum $Z$ of mean $m_0$, a single summand is zero on a miss and otherwise geometric on positive integers with mean $g$. Therefore
$$
 \log\mathbb{E} e^{\theta(Z-m_0)/g}\le C_3\theta^2 m_0/g\qquad(|\theta|\le1/4).
$$
Indeed conditional on a hit the normalized geometric has tail at most $e^{1-z}$ above $z$, so the uniform Taylor remainder costs $O(\theta^2)$ times the hitting probability. This works for independent nonidentical starts too. With $l\ge(\rho+C\eta)h$, put $B=h+l$. Each mean is at most $B$. Hence all three errors are bounded by $\eta B$ except with probability $6\exp(-c\eta^2 B/g)$. Equivalently this gives a deviation bound for $u(x)-(h+l)+(Gs)(x)$ and a separate one for $v_0(x)-h$, so they hold by a union bound in (6).

Outside these failures and (5),
$$
 u(x)-v_0(x)\ge l-(\rho+C_1\eta)h-3\eta(h+l)>0
$$
for sufficiently large $C$ and $R$, since the lower bound is increasing in $l$ for $3\eta<1$. From (2), $B/g\ge cR$. Sum over $x$ and apply (6) to finish (1). This part also permits any number of insertions, since the jump cap in §3 is used only to sample the stationary **law**.

For uniform drive, invariance contracts the distance step by step. For a varying schedule the two finite-horizon tests are the statements proved here. No crossing is guaranteed if a schedule repeatedly neglects some region. Adaptive choices depending on the realized state are outside the assumptions.

## Sources

- [Q] Companion [quantitative cube proof](stationary-input.md), §§2–4. The two tasks share this input.
- [S1] Y. Shmalo, [The density and hockey-stick limits for activated random walk on lattice cubes](https://doi.org/10.5281/zenodo.25160335), Theorem 1.
- [B] Y. Shmalo, [Total variation cutoff for activated random walk on balls under a density hypothesis](https://doi.org/10.5281/zenodo.25163932), Theorem 1 and Lemmas 2–5.
- [D] Y. Shmalo, [Mixing on cubes and conditional cutoff for nonuniformly driven activated random walk](https://doi.org/10.5281/zenodo.25498339), Theorem 2, Corollary 3, §§5–6.
- [R] L. T. Rolla, [Activated Random Walks on Zᵈ](https://arxiv.org/abs/1906.05037), §2.
- [AFG] A. Asselah, N. Forien and A. Gaudillière, [The critical density for activated random walks is always less than 1](https://arxiv.org/abs/2210.04779), Theorem 1.1.
