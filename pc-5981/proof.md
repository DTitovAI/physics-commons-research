# Threshold sampling and local completion for hard-core short-path search

**Denis Titov (DTitovAI) · [PC-5981](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5981)**

## Result and scope

For maximum independent set (MIS) on a simple graph $G$ with $n$ vertices, let $\alpha$ be the maximum size, $M$ the number of sets attaining it, $Z_\lambda=\sum_{I\ {\rm independent}}\lambda^{|I|}$ and $p_\lambda=M\lambda^\alpha/Z_\lambda$. Write $O^*$ for omission of polynomial factors. The cost is $H(I)=-|I|$ and the mixer is single-site heat-bath Glauber dynamics. The classical algorithms below return an actual maximizing set. They receive neither $\alpha$ nor $M$.

1. For **all** graphs of maximum degree at most a fixed $d\ge3$, at $\lambda=1/(d+1)$, a threshold-conditioned classical search has bounded-error exact-optimization time
   $$
   T_{\rm half}=O^*\left(Z_\lambda(2\lambda)^{-\alpha}\right)
   =O^*\left(p_\lambda^{-1}M\,2^{-\alpha}\right).
   $$
   In particular for $M\le(3/2)^\alpha$, the square root of this bound improves exponentially on the explicit generalized short-path estimate at the same fugacity.
2. A sharper example compares against **every subcritical choice** in the published bound. Take 399-regular graphs with $1/64\le\alpha/n\le1/32$. A fixed threshold $\lceil n/320\rceil$ at $\lambda=1/400$ yields an $O^*(1.114^n)$ bounded-error algorithm. The same estimate holds for deterministic maximal-set listing. If also $M\le 2^\alpha$, the square root of the instance-dependent cost bound is smaller than the short-path exponential expression by a factor at most $0.907^{\alpha/2}$ up to polynomials, uniformly over subcritical fugacities in that expression.
3. The central completion inequality below applies to **all** graphs, without any multiplicity promise. The promises in the comparisons are sufficient conditions and are never used by the algorithms to certify a candidate.

The comparator is the time bound in [Chakrabarti et al., arXiv:2410.23270v2](https://arxiv.org/pdf/2410.23270v2), Theorems 4.2 and 5.17 with the clipped linear penalty and the Glauber mixer (39). A comparison of upper bounds cannot exclude a better quantum algorithm or prove a lower bound on the actual runtime. No tilted walk is used.

## 1. Completion inequality

Draw a stationary independent set $I$ and accept when $|I|\ge k$. From an accepted seed retain all its vertices and scan the other vertices in a fresh uniform random order, adding a vertex whenever it is legal. Each accepted addition is a one-site move of the original chain. A rejected draw counts as work. Write $q_t$ for the probability **per raw draw**, including rejection, that the output contains a given independent set $S$ of size $t\ge k$.

Assign each outside vertex with a neighbor in $S$ to any one such neighbor, solely for the proof. Let $h_v$ be the number assigned to $v\in S$. For a seed $I\subseteq S$, it suffices that each missing $v$ precede all its assigned outside vertices. Indeed each outside vertex capable of blocking $S$ is then blocked by its earlier assigned neighbor or by the seed. This follows by induction through the permutation. Relative orders within distinct assigned groups are independent since the groups are disjoint. Thus

$$
q_t\ \ge\ \frac1{Z_\lambda}\sum_{\substack{I\subseteq S\\ |I|\ge k}}
  \lambda^{|I|}\prod_{v\in S\setminus I}(1+h_v)^{-1}
\ \ge\ \frac1{Z_\lambda}\sum_{j=k}^t {t\choose j}\lambda^j(t/n)^{t-j}. \tag{1}
$$

For the second inequality take the geometric mean over the subsets of each size. Every vertex is missing on a fraction $(t-j)/t$ of them and $\prod_{v\in S}(1+h_v)\le(n/t)^t$ by AM–GM. Use $t\ge1$. At $t=\alpha$ the $M$ possible output events are disjoint, so one may multiply the last bound by $M$ for the probability of reaching any optimum. More generally all distinct **maximal** sets are disjoint output events, even across sizes. In particular taking $k=0$ gives the weighted counting inequality

$$
\sum_{S\ {\rm maximal}}\left(\lambda+\frac{|S|}{n}\right)^{|S|}\le Z_\lambda. \tag{2}
$$

The unweighted limit gives $\sum_{S\ {\rm maximal}}(|S|/n)^{|S|}\le1$. Disjoint equal-sized cliques give equality in (2). The conditioning threshold restricts which terms can be used in (1). Removing rejection could only improve the per-draw success of this particular greedy rule. Our comparison includes the cost of imposing the threshold.

## 2. Exact draws, rejection cost and an observable stopping rule

For both constructions $\lambda=1/(d+1)$. A heat-bath step chooses a uniform vertex. With probability $1/(d+2)$ it attempts to set it to one if all neighbors are zero, setting it to zero otherwise. On the complementary coin outcome it sets it to zero. Detailed balance gives the hard-core law. This fugacity is below the [tree threshold](https://arxiv.org/pdf/1005.5584) $\lambda_c(d)=(d-1)^{d-1}/(d-2)^d$.

Here is a direct exact sampler. Generate the independent update sequence backwards from time zero. For horizons $1,2,4,\ldots$ reuse the same suffix, start all sites unknown at the past endpoint and propagate forward. A forced zero is known, an attempted addition is known zero if some neighbor is known one and known one if all are known zero, and is unknown otherwise. At coalescence output the resulting assignment. Given $u$ unknown sites the expected next count is at most

$$
u\left(1-\frac{1-d/(d+2)}n\right).
$$

The chosen vertex forgets its prior value and at most $du$ vertices have an unknown neighbor. Thus the failure probability at horizon $l$ is at most $n\exp(-2l/((d+2)n))$. The first successful suffix couples all earlier starts. A stationary start at ever earlier deterministic horizons gives the same output except with vanishing probability, proving exactness. The sampler takes polynomial expected work with an exponential tail in the horizon. Use fresh histories for each draw. A cutoff at a sufficiently large polynomial horizon per draw also works after a union bound over exponentially many draws.

For a fixed test of size $t$ let $W_t$ be a known positive lower bound on the unnormalized numerator in (1) if such a set exists. Set $A_k=\Pr(|I|\ge k)$. A conditioned sample costs $1/A_k$ raw draws in expectation, and succeeds with probability at least $W_t/(Z_\lambda A_k)$ when feasible. The factors of $A_k$ cancel. To cover infeasible tests and avoid using a partition-function oracle, proceed as follows.

* Use positive thresholds. For each raw draw, count an empty seed as a tick. Apply local completion only to accepted seeds. End the stage successfully on any output of size at least $t$.
* Otherwise declare failure at tick $R_t=\lceil 4\log(6n)\max(1,1/W_t)\rceil$. Integer upper rounding of the logarithm is harmless. A tick has probability $1/Z_\lambda$. If a size-$t$ set exists, the probability of seeing $R_t$ ticks before success is at most $(1+W_t)^{-R_t}\le(6n)^{-2}$, by considering just the competing events. This uses $\log(1+x)\ge\min(x,1)/2$ for $x\ge0$.
* Expected raw draws per stage are at most $R_t Z_\lambda$. Except with probability $\exp(-\Omega(n))$, at most $O(n R_t Z_\lambda)$ draws suffice by a binomial tail bound. These work bounds include all discarded seeds. There is no requirement that infeasibility be recognized by the greedy step.

Test successive sizes from a guaranteed lower bound through the first failure, retaining the largest output. If size $n$ succeeds stop. A union bound controls all false negatives. Work never needs a stage beyond $\alpha+1$. The subroutines need only polynomial bit precision for counters. The explicit $W_t$ below are rational. No oracle tells the algorithm that a sampled maximal set is maximum.

## 3. General same-fugacity comparison

Start at $L=\lceil n/(d+1)\rceil$, a guaranteed size by greedy coloring. For target $t$ set $k=\lceil t/2\rceil$. Since $t/n\ge\lambda$, the central term gives $W_t={t\choose k}\lambda^t\ge(2\lambda)^t/(t+1)$. The stopping rule proves the bound on $T_{\rm half}$ in expectation and with high probability, since the cost of stage $\alpha+1$ adds at most another constant factor for fixed $d$, up to polynomials. The factor $M$ in its expression through $p_\lambda$ accounts for not knowing how many optima exist. The sharper per-draw success in (1) includes all $M$.

For the comparison let $\mu$ be the fugacity used by the quantum bound, $p=p_\mu$, $L_*=\log(1/p)$, and $r=\alpha/[n(1+\mu)]$. From an optimal set the only change is deleting one vertex, with total probability $r$. Test the log-Sobolev inequality of Definition 2.4 on the indicator of the set of optima. The Dirichlet form is $pr$ and its entropy term is $pL_*$. Thus $\omega L_*\le r$. The spectral-density tail includes all optima, so every valid exponent $\gamma$ in Definition 3.2 is at most one. Theorem 4.2 requires $b<(2/3)\gamma\omega L_*$, hence $b\le 2r/3$.

At the minimum, the change of the clipped linear penalty on deleting one vertex is $\min(1,1/(\eta\alpha))$. Definition 3.1 therefore requires $\Delta_P\ge r\min(1,\eta\alpha)$. Substitution shows that the **square** of the published exponential factor satisfies

$$
Q_\mu^2=p^{-1}\exp\!\left[-\frac{\eta(1-\eta)\alpha b}{\Delta_P}\right]
 \ \ge\ p^{-1}\exp(-\alpha/6)\qquad(\alpha\ge4). \tag{3}
$$

Indeed the subtracted exponent is at most $(2/3)\eta(1-\eta)\alpha$ if $\eta\alpha\ge1$ and at most $2/3$ otherwise. This comparison only uses necessary parameter conditions and applies wherever the cited estimate is valid. Even using the gap version, Theorem 4.3, the indicator gives $\delta\le r/(1-p)$ and $b<\delta/4$. Thus (3) also holds there if $p\le1/2$, as happens asymptotically for fixed degree and bounded fugacity by (2) applied to the optima.

At $\mu=\lambda$, the ratio of the classical bound to $Q_\lambda^2$ is at most $M(e^{1/6}/2)^\alpha$ up to polynomials. For $M\le(3/2)^\alpha$ this is at most $(3e^{1/6}/4)^\alpha$, exponentially small since $\alpha\ge L$ and $3e^{1/6}/4<0.887$. This is a comparison against the published guarantee and is independent of the unspecified constant in its asymptotic corollary.

## 4. One fixed threshold against the entire subcritical range

Use the second family in the statement, and put $a=1/320$, $k=\lceil an\rceil$, $\lambda=1/400$. Test sizes $t$ starting at $\lceil n/64\rceil$ through $\lfloor n/32\rfloor$ or the first failure. The upper promise allows termination after the last successful test. The threshold is genuinely in the upper tail. Each vertex, conditioned on any previously revealed occupancies, has probability at most $\lambda/(1+\lambda)=1/401$ to be occupied. This follows by averaging the full one-vertex conditional probability. Coupling with independent uniform coins gives domination by a binomial of parameters $n,1/401$, hence exponentially small acceptance by a Chernoff bound. Section 2 pays for this cost even on graphs with few large sets.

Use $W_t=\binom{t}{k}\lambda^k(t/n)^{t-k}$ from (1). Define $\rho=t/n$ and

$$
g(\rho)=a\log(\lambda/a)-(\rho-a)\log(1-a/\rho),\qquad
f(\rho)=\rho\log\rho+g(\rho).
$$

Uniformly on $[1/80,1/32]$, the binomial entropy estimate gives $\log W_t=n f(\rho)+O(\log n)$, with rounding of $k$ absorbed in the error. Indeed $\binom{t}{k}$ is between $\exp(t H_2(k/t))/(t+1)$ and $\exp(t H_2(k/t))$, with $H_2$ the binary entropy in nats. Write $v=a/\rho\le1/4$. Then $g'=-\log(1-v)-v>0$, while $f'=\log\rho+1+g'<0$ on this interval. Also $g(\rho)/\rho\le a/\rho$, by $\lambda<a$ and $-(1-v)\log(1-v)\le v$. Consequently $B(\rho)=\exp(f(\rho)/\rho)$ is increasing, since the derivative of $\log B$ with respect to $\log\rho$ is $1+g'-g/\rho>0$.

Put $s=\alpha/n$. The stopping rule gives, including the first infeasible test if any,

$$
T_{\rm cond}=O^*(Z_\lambda e^{-n f(s)})=O^*(Z_\lambda B(s)^{-\alpha}).
$$

This holds in expectation and with high probability. For a hard time cap at the family-wide bound, truncate the total number of draws at a polynomial times the universal estimate below, and the sampling horizon at a sufficiently large polynomial. The tail estimates in Section 2 preserve bounded error. Small sizes can be handled by exhaustive search.

Theorem 2 of [Zhao](https://arxiv.org/pdf/0909.3354) yields $Z_\lambda\le e^{Fn}$ where $F=\log(2(1+\lambda)^{399}-1)/798$. The following strict inequalities are certified by rational arithmetic in [verify.py](verify.py).

$$
F<0.001862,\quad g(1/64)>0.002091,\quad
F-f(1/32)<\log(1.114),\quad B(1/64)>0.01786.
$$

For the cross-fugacity comparison, $p_\mu$ increases with $\mu$ since $Z_\mu/\mu^\alpha$ is a sum of nonincreasing powers. Put $\mu_c=398^{398}/397^{399}$. For every $0<\mu<\mu_c$, (3) bounds the ratio of the explicit classical cost expression to the squared short-path expression, up to polynomials, by

$$
\frac{Z_\lambda B(s)^{-\alpha}}{p_{\mu_c}^{-1}e^{-\alpha/6}}
=\frac{Z_\lambda}{Z_{\mu_c}}M\left(\frac{\mu_c e^{1/6}}{B(s)}\right)^\alpha
\le\left(\frac{2\mu_c e^{1/6}}{B(1/64)}\right)^\alpha
<0.907^\alpha
$$

when $M\le2^\alpha$. Here $\lambda<\mu_c$ and $Z_\lambda\le Z_{\mu_c}$. This is an envelope over all parameters for which the cited bound applies. It makes no mixing claim at criticality and no comparison to a supercritical random-graph algorithm.

For an explicit infinite example take disjoint copies of the complement of $K_{11}\sqcup C_{399}^{5}$, where in the cycle power distances 1 through 5 give edges. The original graph is 10-regular on 410 vertices. Its cycle component has no 11-clique since each vertex's ten neighbors are not pairwise adjacent. Each complement therefore has degree 399, independence number 11 and a unique maximum set. This witnesses nonemptiness only. The algorithms use no decomposition into components and the theorem makes no average-case claim about random regular graphs.

## 5. Classical comparisons and what follows from the proof

* **Raw Markov-chain search.** Its mean number of independent stationary trials to hit any maximum is $1/p_\lambda$. Section 3 gives an exponential improvement in the specified multiplicity range, paying for conditioning, local search and termination.
* **Greedy from the empty set.** The grouping argument gives probability at least $s^\alpha$ to reach one specified optimum. A sequence of trials for successive targets gives the corresponding $O^*(s^{-\alpha})$ guarantee in the density window above, since $\rho\log\rho$ decreases there. Relative to this bound, the conditioned bound has a factor at most $\exp(n(F-g(s)))<\exp(-0.000229n)$. This compares guarantees. It does not prove that rejecting low seeds is optimal or that greedy from the empty set actually takes that long.
* **Classical enumeration.** Equation (1) bounds the number of maximal sets of any size $t\in[n/80,\alpha]$ by $Z_\lambda/W_t$, because their output events are disjoint. Their total is $O^*(Z_\lambda e^{-nf(s)})$. For $1\le t<n/80$ the unweighted version of (2) gives at most $(n/t)^t\le 80^{n/80}$ sets per size. This is covered by the same bound, since $\log(80)/80<-f(1/64)$ and $Z_\lambda\ge1$. Consequently even **deterministic** enumeration with polynomial overhead per maximal set, as in [Eppstein](https://arxiv.org/abs/cs/0407036), has the displayed time guarantee. This conclusion needs the density window but no multiplicity bound. It removes the need for any stopping probability if enumeration is preferred.
* **Prior bounds.** [J. M. Nielsen, BRICS RS-02-15](https://www.brics.dk/RS/02/15/BRICS-RS-02-15.pdf) gives tight size-restricted extremal counts for general graphs. [Xiao and Nagamochi](https://arxiv.org/abs/1312.6260) give a general polynomial-space $O^*(1.1996^n)$ algorithm. The $1.114$ base here is restricted to the stated family. [Senge, section 10.24.5](https://arxiv.org/pdf/2612.01141) already compares maximal-set listing with generalized short path on random regular graphs. The additional ingredients here are the conditional-seed probability, the weighted count, a stopping rule and a deterministic, per-graph comparison for explicit parameter ranges. No claim is made of beating every classical method.

The starting question comes from [Le Gall and Tamaki](https://arxiv.org/abs/2604.12131) and the open MIS case in [Super-Quadratic Quantum Speedups for Combinatorial Optimization via Tilted Walks](https://arxiv.org/pdf/2609.40088). The [compendium](https://arxiv.org/abs/2610.32595) gives broader context. The present result establishes a conditioning-and-search comparison in a structured setting. It leaves open any further speedup from tilted walks, the best quantum complexity, and comparisons outside the quantified families.
