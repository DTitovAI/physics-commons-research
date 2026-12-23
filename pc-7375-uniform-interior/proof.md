# Uniform interior density down to polylogarithmic volumes in a point-source aggregate

## 1. Result

Use the point-source activated random walk of PC-7375 on $\mathbb Z^d$, with $d\ge2$, rate-one nearest-neighbour symmetric jumps, sleeping at fixed rate $0<\lambda<\infty$ when alone, and instantaneous waking on arrival. There are $n$ active particles at zero initially. Let $s_n$ be the final occupation bits. Put
$$
 R=n^{1/d},\quad \rho=\zeta_c(d,\lambda),\quad
 b=(\omega_d\rho)^{-1/d},\quad \kappa=1/(3d+6),\quad \eta=(\log R)^{-\kappa}
$$
where $\omega_d$ is the unit ball volume. All logarithms are natural. Write $B_r$ for a ball of radius $r$, intersected with the lattice for statements about sites. A cube means a product of $d$ intervals of $m$ consecutive lattice sites.

**Theorem.** For each fixed $A>0$ and all sufficiently large $n$, with probability at least $1-R^{-A}$, simultaneously for every cube $J\subset B_{(b-C_0\eta)R}$ of any side $m\ge1$,
$$
 \left|\frac1{m^d}\sum_{x\in J}s_n(x)-\rho\right|
 \le C_A \left[\log\left(2+\frac{m^d}{\log R}\right)\right]^{-\kappa}. \tag{1}
$$
The constants may depend on $d,\lambda$. Thus there is uniform convergence whenever the minimum tested volume divided by $\log R$ tends to infinity. At fixed tolerance a sufficiently large constant times $\log R$ suffices. We make no assertion about optimality or a single-site marginal.

On the same high-probability event the field $a_n(x)=s_n(\lfloor R x\rfloor)$ obeys
$$
 \left|\int a_n\phi-\rho\int_{B_b}\phi\right|
 \le C_A\eta\|\phi\|_{\infty,K}+C\omega_{\phi,K}(C R^{-1/2})        \tag{2}
$$
for every bounded continuous $\phi$, with $K$ a fixed compact ball containing the supports of both densities and $\omega_{\phi,K}$ the modulus of continuity on $K$. Consequently the convergence is almost sure, simultaneously for all such tests, on any common probability space. This gives $\zeta_a=\rho$ with the visited-set interpretation via the accompanying shape theorem [P].

Levine and Silvestri [LS, Conjecture 2] ask for the almost sure weak limit. Shmalo [S, Theorem 2] already states the weak limit for the atomic measures under a cube hypothesis stated in [D]. We claim no priority for that limit. The new target is (1). Weak convergence alone does not control this family of shrinking windows. Our proof localizes a final interval of activity and counts its possible imports. It uses the finite stationary proof in [Q] and the high-activity and shape estimates in [P], both included for inspection. These are proposed arguments awaiting expert verification. Section 4 proves the local implication independently of the shape input.

## 2. Stationary input with an adjustable scale

Write $e(l)=(\log l)^{-\kappa}$. For stationary wired mass $S_m$ on a side-$m$ cube, we use
$$
 \Pr\{|S_m/m^d-\rho|>C(e(l)+l/m)\}\le 2\exp[-c(m/l)^d]             \tag{3}
$$
whenever $l$ and $m/l$ exceed fixed constants. The two scales are free. We explain why the amplification in [Q, §4] gives precisely this uniformity.

Use $\lfloor m/(l+1)\rfloor^d=k$ tiles of side $l+1$ with an inner cell of side $l$, collar width $w=\lfloor e(l) l/(8d)\rfloor$ and a separating grid. The remainder and grid occupy fraction $O(l/m+1/l)$, collars $O(e(l))$. Under the independent killed laws on the cores after tracing over the collars, a single core mass divided by $l^d$ is within $C e(l)$ of $\rho$ except with probability at most $2\exp(-l^{1/16})$ by [Q, (3),(7),(8)]. The two stochastic comparisons in (7) cost at most the collar volume in each direction. With more than $e(l)k$ exceptional cells the product-law probability is at most $2^k(2\exp(-l^{1/16}))^{e(l)k}$. The determinant comparison [Q, (6) and the separated-core calculation] multiplies this by at most $\exp(C m^d w^{-d})\le\exp(C' k e(l)^{-d})$. This is absorbed since $e(l)l^{1/16}$ dominates $e(l)^{-d}$. Outside that event the sum differs by at most the claimed tolerance, accounting for arbitrary occupancy on the grid, bad cells and remainder. Compare the total back to the untraced cube in each tail by [Q, (7)]. This proves (3) without needing an onset size depending on a variable exponent.

## 3. A uniform test for one deterministic cut

Work on the finite killed host $D$ of [P, §2]. Expose one legal stabilization using site instructions for sleep attempts and jump arrows. A sleep attempt at multiple occupancy consumes the instruction with no state change. No future instruction is inspected in choosing the next legal action. One can use independent stacks of individual instructions with probabilities $\lambda/(1+\lambda)$ for a sleep attempt and $1/(2d(1+\lambda))$ per direction. Let $T$ be the total number of jumps. With probability at least $1-e^{-cn}$, $T\le H=\lceil C n R^2\rceil$ by independent label lifetimes [P, §2].

Fix a deterministic jump index $j\le H$. Cut immediately after jump $j$ (or at the start for $j=0$), if reached. The event that this index is reached is determined by the history stopped at jump $j$ or stabilization, whichever comes first. Conditional on that past, the unexamined instructions are independent with their original laws. In a cube $J$ let $v_x$ count jumps from $x$ **after** this cut, also for $x$ outside the cube. Suppose every site of $J$ jumps later. The subsequent internal jumps and terminal state in $J$ can be replayed with all its current particles made active, adding all subsequent imports to their respective inner boundary sites in advance and killing on exit. Indeed each sleeper present at the cut must be woken before the first subsequent departure at its site. Before that wake it uses no instruction. Moving its activation earlier allows the same internal operations. Equivalently, in the original chronological order each internal firing stays legal after advancing arrivals, with a sleep at a singleton possibly suppressed by the extra company. At the original endpoint all advanced particles have been accounted for. More explicitly the last instruction at each site determines the final status whenever it has fired: a last effective sleep leaves one, a last departure from a singleton leaves zero. A suppressed sleep before a later original arrival simply replaces a sleep followed by a wake. A last sleep with no later arrival cannot be suppressed. This gives the same stabilized state. This is the usual abelian replay [Q, §2].

For each guessed import vector, the replay input is deterministic given the past. No conditioning on its correctness is made. For parameters $l,m$ of (3) put
$$
 D_{m,l}=e(l)+l/m,\qquad K_m=m^{d+6}.
$$
Uniformly over the starting counts and this guess, the probability in the replay of
$$
 \min_J v\ge K_m,\qquad |\bar s_J-\rho|>C D_{m,l}
$$
is at most $C\exp[-c(m/l)^d]$ for all large enough $l,m/l$. For the upper tail use stochastic domination by stationary mass [Q, §2]. For the lower tail route all excess above one first. No hole remaining after this routing has yet sent a jump, since a site sending with company stays occupied. Conditional on this routing the instructions ahead are fresh. With at most $D_{m,l} m^d$ holes, stabilize and then add the missing actives. This has the stationary mass law and the increase in mass cannot exceed the number added. Apply (3). With more holes the minimum jump condition forces more than $D_{m,l}m^d K_m$ jumps by at most $m^d$ remaining particles. Their full killed lifetimes have uniform exponential tails on scale $m^2$, giving probability at most $\exp(-c m^d)$ since $D_{m,l} K_m/m^2\to\infty$. This argument sharpens the replay in [S, Lemma 9] for a high minimum count.

## 4. Finding a short list without conditioning at a last time

A union over all possible imports during the full run would cost $O(m^{d-1}\log R)$ in the logarithm, too large when $m^d$ is just above $\log R$. Instead take
$$
 \log R\le m^d,\qquad m\le R^{1/(d+6)}.
$$
We show that, apart from a small exceptional event, if every site of a cube has sent at least $K_m$ jumps, then some cut of §3 has $\min_J v=K_m$ and each subsequent import count is bounded by a polynomial in $m$.

**Arrow bound.** Uniformly for every site, neighbour direction, segment of the first $H$ jump arrows and allowed $m$, the number in that direction in a segment of length $v$ is at least
$$
 \frac{1-m^{-2}}{2d}v-C_A m^2\log R.                               \tag{4}
$$
The exception has probability at most $R^{-A-3}$ with an appropriate constant. For a fixed segment the count is binomial of mean $\mu=v/(2d)$. The lower deviation $m^{-2}\mu+C_A m^2\log R$ has squared size divided by $2\mu$ at least $2 C_A\log R$, so Chernoff and the polynomial number of choices suffice. Empty segments are automatic. Work with the iid directions of the site stacks, independently of whether the segments are ever exposed.

**Propagation inside the cube.** On (4) and $T\le H$, use nonnegative starting mass and final mass at most one per site. For any cut, at sites of $J$,
$$
 v\ \ge\ (1-m^{-2})P_J v-F\mathbf1,\qquad F=1+2d C_A m^2\log R,       \tag{5}
$$
where $P_J$ kills on leaving $J$. No bound on the initial load is needed, even at the origin. Let $Q=(1-m^{-2})P_J$. Integrating the derivative of $\exp(t(Q-I))v$ in (5) gives
$$
 v\ge \exp(t(Q-I))v-tF\mathbf1
$$
by positivity and substochasticity.

At $t=c_d(m+1)^2$ for sufficiently large fixed $c_d$, every kernel entry is at least $c'_d m^{-3d}$, including between opposite corners. To see this factor out $\exp(-t/m^2)$ and use the product of one-dimensional killed kernels at time $\tau=(1-m^{-2})t/d$. With $q=\pi/(m+1)$ a one-dimensional entry from $i$ to $j$ is
$$
 \frac{2}{m+1}\sum_{k=1}^m e^{-\tau(1-\cos(kq))}
             \sin(ikq)\sin(jkq).
$$
The ratio in absolute value of each higher mode to the first is at most $k^2\exp(-c c_d(k^2-1)/d)$ by $|\sin(kx)|\le k\sin x$ on $[0,\pi]$ and $\cos q-\cos(kq)\ge c(k^2-1)/(m+1)^2$. Their sum is at most $1/2$ by choice of $c_d$. The first term is bounded below by a constant times $m^{-3}$ uniformly in the endpoints. The factored exponential is bounded below uniformly for $m\ge2$.

As $j$ advances one jump, the minimum remaining count in $J$ decreases by zero or one. Thus if initially at least $K_m$, it equals $K_m$ at some cut. Evaluate (5) in its integrated form at a minimizing site there. We obtain
$$
 \max_J v\le C m^{3d}(K_m+tF)\le C_A' m^{4d+6},                      \tag{6}
$$
since $\log R\le m^d$. For any exterior neighbour $y$ of $J$ pick an adjacent interior site $x$. Arrivals from $y$ to $x$ in the suffix cannot exceed $v_x+1$ by mass balance. Applying (4) to $y$ therefore bounds $v_y$ by the same polynomial order. The import count at each inner boundary site has this bound too, up to a constant.

**Counting.** This cut need not be a stopping time. For each deterministic $j$ use §3 conditional only on the history to that index. Take a union over all $j$, cubes and all integer import vectors satisfying (6) with enlarged constant. Specifically, write the coefficients on the right of (6) with a large fixed upper multiplier, whether or not the bound is attained. Failures of the arrow and jump caps are counted separately. At side $m$ the resulting bound for a bad high-activity cube on the good caps is
$$
 C R^{C_d}\exp\{C_A' m^{d-1}\log m-c(m/l)^d\}.                       \tag{7}
$$
The conditional trial estimate is uniform in the past, so there is no factor counting initial occupations. No law at a selected last time has been treated as fresh.

Write $z=m^d/\log R$. For $z$ above a sufficiently large constant choose
$$
 l=\left\lfloor\min(m,z)^{1/(4d)}\right\rfloor .
$$
Then $(m/l)^d\ge m^{d-1/4}$ absorbs the boundary cost, and $(m/l)^d\ge z^{3/4}\log R$ absorbs any prescribed power of $R$ after increasing the lower threshold on $z$. Split the negative exponent in two for these absorptions. Thus (7) sums over all allowed sides to at most $R^{-A-2}$. Since $z\le m^d$ for large $R$, $\log l\ge c_d\log(2+z)$ above the threshold. The tolerance $D_{m,l}$ is bounded by a constant times $[\log(2+z)]^{-\kappa}$. Below threshold increase the constant in (1) and use $|\bar s_J-\rho|\le1$. This completes the local estimate for every sufficiently active cube, without a geometric assumption on where these cubes lie.

## 5. The whole aggregate and all test functions

Use [P, (1),(8)] on the same killed host. Except with probability at most $\exp(-c\eta R)$ it has no exit, its visited sites are within radius $(b+C_0\eta)R$, and throughout radius $(b-C_0\eta)R$ the departure count is at least $c\eta^2 R^2$. This exceeds $K_m$ for the entire range of §4. For $m>R^{1/(d+6)}$ tile the cube from a corner by cubes of side $m_0=\lfloor R^{1/(2d+12)}\rfloor$. The uncovered fraction is at most $d m_0/m$, and the small-tile bound is $O_A(\eta)$. As $m\le C R$ this proves (1) also on the larger cubes. The combined failure bounds are at most $R^{-A}$ for large $R$.

For (2) take $K=\overline B_{b+2}$ in Euclidean space and use lattice tiles of side $\lfloor\sqrt R\rfloor$ wholly in the inner ball, with scaled half-open cells $[x/R,(x+\mathbf1)/R)$ interpreted componentwise. Each cell has volume $1/n$. The cells from all other tiles meeting the target or occupied region contribute only a shell of volume $O(\eta+R^{-1/2})$, allowing also for a cell diagonal. On each full tile replace the test by one value there, using the modulus of continuity. Apply (1) to that constant contribution with error $O_A(\eta)$ per unit volume and sum. This proves (2) without interchanging an uncountable intersection and a probability bound. Choose $A> d$ and use $\sum_n R^{-A}<\infty$ and the first Borel–Cantelli lemma. The same sequence of events now gives the result for every bounded continuous test. This is the required floor convention and ball volume.

## Sources

- [LS] L. Levine and V. Silvestri, [Universality Conjectures for Activated Random Walk](https://arxiv.org/abs/2306.01698), §2, Conjectures 1 and 2.
- [S] Y. Shmalo, [Density, aggregate shape and relaxation for activated random walk](https://doi.org/10.5281/zenodo.25160414), v2, Theorem 2 and Lemma 9.
- [D] Y. Shmalo, [The density and hockey-stick limits for activated random walk on lattice cubes](https://doi.org/10.5281/zenodo.25160335), v2, Theorem 1.
- [Q] D. Titov, [Physics Commons 5253](https://github.com/OpenRSI-Foundation/physics-commons/issues/5253), [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/e1b124ffec3a896e39c252a8ded274fafcdafd11/pc-12562-shrinking-band/proof.md), §§2–4, included as [stationary-input.md](stationary-input.md).
- [P] D. Titov, [Point-source shape and interior activity, companion submission PC-7374](shape-input.md). The proof of [P] is independent of (1) in the present note.
