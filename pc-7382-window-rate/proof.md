# Incompressibility of the wired sleeper law and the cost of a full window

## 1. Precise limit and results

Fix $d\ge1$ and $0<\lambda<\infty$. Write $B_L=[1,L]^d\cap\mathbb Z^d$, $v=L^d$, $p_s=\lambda/(1+\lambda)$ and $\pi_U$ for the stationary law on finite $U$ with jumps out killed. Let $S_B$ count sleepers in $B$. We use the two assumptions in PC-7382 as follows.

1. The laws on fixed windows converge to a common law $\pi$ as the wired boxes exhaust the lattice. It suffices that this hold along increasing **box** exhaustions, which is already enough for the moving windows below. Levine and Silvestri define the law in their Conjecture 20 using Conjecture 13, which assumes a common limit even for arbitrary finite exhaustions.
2. For an isolated cube $S_{B_L}/v\to\zeta_s$ in probability under $\pi_{B_L}$.

We prove the answer to Conjecture 20 is **yes** with these hypotheses: for every $t>\zeta_s$, some $c>0$ satisfies
\[
                       \pi(S_{B_L}\ge tv)\le e^{-cv}
                       \qquad(L\ge1).                               \tag{1}
\]
In fact a bulk law obtained by sampling the root uniformly in large cubes also works. We indicate exactly where the limit assumption enters. In recurrent dimensions convergence only at the center of one sequence, without a common box limit or spatial averaging, would be a different assumption. We make no implication from that weaker assumption.

There is a rate refinement. Set $p_L(t)=\pi_{B_L}(S_{B_L}\ge tv)$ and $q_L(t)=\pi(S_{B_L}\ge tv)$. For $\zeta_s<t\le1$,
\[
 I(t)=\lim_L -L^{-d}\log p_L(t)
     =\inf_{k\ge1}-k^{-d}\log p_k(t)\in(0,-\log p_s],
 \qquad
 \liminf_L -L^{-d}\log q_L(t)\ge
 \begin{cases} I(t)/2 &d=1,\\ I(t)&d\ge2.\end{cases}                 \tag{2}
\]
At $t=1$ the bulk limit exists and equals $I(1)$ for $d\ge2$. This last assertion compares logarithmic probabilities of a completely filled window under two different laws.

**Dependencies and contribution.** Shmalo's determinant comparison, sparse rows and collar amplification are central inputs. His determinant paper already proves (1) on the line and near full occupancy under its stated limit assumptions. His later amplification and the earlier sparse bound together suffice for the qualitative extension to intermediate densities. We make that implication explicit. Our extra steps are a planar comparison retaining the entire volume exponent via logarithmic resistance, a finite-cube rate formula via the one-edge comparison, and a reverse inequality at full occupancy by reserving one particle per window site. We give the arguments below so the exact dependence on the two limits is visible. Identification of $\zeta_s$ with any infinite-system fixation density is unnecessary.

## 2. Finite comparisons

Let $P$ be a finite walk matrix with row deficits sent to a sink reachable from every vertex. Write $\Delta_J=\det(I-P_{JJ})$. Use independent instruction stacks, with a sleep instruction of probability $p_s$ and otherwise a walk instruction. Sleep works only for a singleton. With all input active, a site receiving $j\ge1$ particles in total sends $j-\xi(j)$ jumps, with $\xi(j)$ the presence of a sleep before its $j$th jump after the preceding jump, starting from the beginning for $j=1$. At zero input there is no jump. This response is nondecreasing. We use ordinary abelianness, the least-action bound by any acceptable stabilization (which can wake a sleeper to topple it), and fresh unexplored stacks as in Rolla, Section 2. Starting with one active everywhere samples $\pi_U$ by Levine and Liang. To see invariance, extras may be routed out first, always with company, leaving fresh stacks and the original input. Commute the addition past stabilization to deduce invariance for each drive site. Termination follows by forcing jumps down a sink tree with positive probability in boundedly many instructions for bounded mass.

For a partition into blocks $B$, let exits from each block be killed in its separate law. We use Shmalo's comparison
\[
 \pi_U(E)\le\frac{\prod_B\Delta_B}{\Delta_U}
                (\bigotimes_B\pi_B)(E) .                            \tag{3}
\]
This is Theorem 1.1 of his determinant paper with all interblock entries deleted. See also Lemma 8 of his nonuniform mixing paper, and Lemmas 6–7 of the density and relaxation paper for the counting argument. It applies equally to the trace kernels below. To recall why, $\Delta_J$ is the probability of no internal directed cycle for a single independent arrow per site, by inclusion-exclusion. For source $b\ge0$ the expected number of balances $z=b+I(z)$ of nonnegative integers, with $I(z)$ the arrivals from arrow prefixes of lengths $z$, is $1/\Delta_U$. Following surplus to the sink consumes forced arrows of every balance, reducing to zero source on fresh stacks. For source one everywhere, routing to the sink gives the unique balance with acyclic last arrows: any extension consists of balanced arrows within its support and forces a last-arrow cycle there. Delete the last arrows. For a prescribed acyclic family the remaining source is its nonsink arrivals, again nonnegative, and conversely appending that family restores a balance. At fixed lengths the arrow weights factor. Summing nonnegative terms gives one equal to $\Delta_U$ times the common expected count.

For (3), start two active everywhere. Sum over guesses of all interblock arrival counts advanced to the start of each block. Actual counts reproduce its internal stabilization, by commuting arrivals forward. In each block first route excess above one out, then stabilize one per site. Keep the second-stage bits jointly with their cross-arrivals $h$ on fresh stacks for this fixed guess. The first-stage lengths $z$ obey $z={\bf1}+h+I(z)$ and determine the guesses together with $h$. All lengths are positive. The last first-stage arrows are acyclic within each block, since an internal arrival would require another departure from a vertex already holding one. Along a putative cycle the last departure times would therefore strictly increase. Delete these arrows and bound by all balances for source $h$ plus their nonsink arrivals. The cost is at most $\prod_B\Delta_B/\Delta_U$ by the preceding count. Summing out $h$ leaves independent second-stage samples. This proof never conditions independent blocks on the true passage counts.

We also need the stochastic lower comparison of [PC-10344](https://github.com/OpenRSI-Foundation/physics-commons/issues/7470): stationary **total** mass dominates the sum of the independent cut-block masses. Here are details for removing a single jump edge by sending its weight to the sink. Let $Q$ denote the cut kernel and $P$ the original. At the changed vertex use $P$ before instruction $j$, a forced jump to $y$ at $j$, and $Q$ afterwards. Write $F(y)$ for the probability of a final mass at least $k$, including histories missing the mark. For each $x$, postpone $x$ while another site is active, up to stabilization or the mark, tentatively sent out. If the mark occurs, $x$ is empty or active since a prior successful sleep there would have ended the process. The unused tails have law $Q$ because the only differing row has reached its mark. For each fixed postponed vertex the same order must be used for all possible destinations. Inserting the jump to $x$ now adds one active. Force this extra through its first jump by acceptable topplings. The background at $x$ is restored before delivery of that jump. Acceptable stabilization can only increase total exits, hence $F(x)\ge QF(x)$ with the sink value included. By abelianness the same unconditioned vector is used for each postponed vertex. On histories not reaching the mark the tail indicator is unchanged for all destinations. Absorption gives $F(x)\ge F(\partial)$. Restoring the original edge at instruction $j$ thus increases each mass tail. Iteration and almost sure stabilization of the original process give the comparison. Repeating for all cut edges proves the assertion. This does not give stochastic order for a prescribed marginal inside $U$.

## 3. Isolated windows and a rate

We recall the collar argument of Shmalo, Section 2.3 of *Density, aggregate shape and relaxation*, using only the second assumption and its own limiting constant. At any fixed $\epsilon>0$,
\[
      \pi_{B_L}(|S_{B_L}/v-\zeta_s|>\epsilon)\le C e^{-c v}.         \tag{4}
\]
For $0<\epsilon<1$ put $\eta=\epsilon/12$. Tile a large cube $U$ with full periods of side $m+1$. Inside each take a cell of side $m$ and remove its collar of width $w=\lfloor\alpha m\rfloor$, leaving a core. Take fixed $\alpha>0$ small so each collar has size at most $\eta m^d/2$, then $m$ large. The $k$ cells cover at least $(1-\eta)|U|$ for large $U$. Write $C_0$ for the union of cores, $W$ for collars and $\Gamma$ for all other sites including gaps.

Trace the walk on $E=C_0\cup\Gamma$ by skipping visits to $W$, with kernel
$Q=P_{EE}+P_{EW}(I-P_{WW})^{-1}P_{WE}$. If $Z$ is its stationary mass, in stochastic order
\[
                        Z\le_{\rm st} S_U\le_{\rm st} Z+|W|.
\]
For the first inequality suppress sleep in $W$. This increases jump counts by the monotone response rule and hence increases losses. First route the particles in $W$ to $E$ or the sink, then route extras with company on $E$ and no sleep in $W$. For the second inequality force a sleep opportunity in every gap in $W$, decreasing losses. This reserves one there and sends on every excess. Both constructions induce fresh trace arrows on $E$. The same inequalities compare an isolated cell with its traced core, since leaving a cell meets a gap or the sink. Thus the restriction of $Q$ to each core gives the corresponding isolated trace law, whose mass $Y$ satisfies $q_m=\Pr(|Y-\zeta_s m^d|>\eta m^d)\to0$ by the assumed convergence.

Apply (3) to the cores and $\Gamma$ in this trace. By block elimination the logarithm of the comparison factor is
\[
 \log\frac{\Delta_{\Gamma\cup W}\Delta_{C_0\cup W}}{\Delta_U\Delta_W}
                        \le C_d |U|w^{-d}.
\]
Indeed expanding $-\log\Delta_J=\sum_{l\ge1}\operatorname{tr}(P_{JJ}^l)/l$ leaves only closed walks visiting both cores and gaps, with displacement at some time at least $w/2$ from their start. Here $Q$ has no direct core-to-core jump, since excursions between different cells have to meet the gap. The two Schur complements for the union of cores and for the gap give precisely the displayed determinant quotient. At length $2l$ the probability of free return with such displacement is bounded by $C l^{-d/2}\exp(-c w^2/l)$. Split at half time, using reversal, the maximal exponential bound for bounded centered coordinate steps on the first half, and the maximal free transition probability on the second. The latter follows by Fourier inversion of the simple-walk multiplier, with Gaussian bounds around its two absolute maxima. Odd returns are impossible. Summing over dyadic times proves the estimate.

The cost is at most $\exp(C_{d,\alpha} k)$. If fewer than $\eta k$ cores deviate, the sum of their masses including exceptional cores differs from $\zeta_s km^d$ by at most $2\eta km^d$. Gaps, uncovered volume and the collar correction fit within the remaining tolerance. Apply the stochastic comparisons separately to each tail. By (3) and independence under the comparison law their combined cost is at most $2\exp(C_{d,\alpha}k)2^k q_m^{\eta k}$. Choose $m$ fixed large enough that the exponential base is below one. This proves (4).

For each $k$ tile $B_L$ by $\lfloor L/k\rfloor^d$ cubes of side $k$ and $r$ remaining singletons. By the total-mass comparison of Section 2,
\[
                 p_L(t)\ge p_k(t)^{\lfloor L/k\rfloor^d} p_s^r .   \tag{5}
\]
If every cube reaches its threshold and all leftover sites are occupied, the sum reaches the threshold, including rounding for real $t\le1$. Also $p_L(t)\ge p_s^v$ by immediate sleep. Take logarithms, send $L$ to infinity at fixed $k$, and use the infimum as the reverse bound. This proves the isolated limit in (2), strictly positive by (4) at any tolerance below $t-\zeta_s$.

## 4. A planar cost for sparse windows

Let $E_0$ be any event on a cube $B_L$, with probability $p$ under $\pi_{B_L}$. Place $n$ adjacent translates of this cube along the first axis in the middle of a cube of side $nL$. For any $k$ selected windows with indices $i_1<\dots<i_k$, use (3) with each selected window as a block and all remaining sites as one block. Their joint probability of $E_0$ is at most $p^k$ times a determinant ratio.

Bound the ratio as in Shmalo's Lemma 4.3. Deleting the internal vertex boundaries of all selected windows kills all connecting edges and can only increase the determinant, by the cycle interpretation. For a deletion at $x$ in the remaining domain $D$, the multiplier is $G_D(x,x)$ by the cofactor formula. For $d\ge3$, this is bounded by the free Green diagonal $g_d<\infty$ (the return bound above). Thus even one window in any finite domain has
\[
             \Pr(E_0)\le g_d^{s_L}p,\qquad s_L=|\partial_{\rm in}B_L|. \tag{6}
\]

For $d=2$, if a point $z$ outside $D$ is at path distance at most $r\ge1$, then
\[
                        G_D(x,x)\le C\log(2+r).                      \tag{7}
\]
Extend $f=G_D(x,\cdot)$ by zero. Its lattice Dirichlet form for $I-P_{\rm free}$ is $f(x)$. Fourier inversion and Cauchy-Schwarz give
\[
 f(x)^2=|f(x)-f(z)|^2\le f(x)
 \int_{[-\pi,\pi]^2}
 \frac{|1-e^{iu\cdot(x-z)}|^2}{1-(\cos u_1+\cos u_2)/2}
 \frac{du}{(2\pi)^2}.
\]
Split the integral at $|u|=1/r$ and use $\min(4,r^2|u|^2)$ in the numerator. This proves (7). If a neighbor is already removed, the simpler multiplier bound is four by the immediate escape probability.

Remove each selected boundary in increasing order of its window, starting at its lower corner. Other boundary sites can follow a connected order at cost at most four each. The first anchor is within $Li_1$ steps of the outside. Each subsequent anchor is at most $L(i_j-i_{j-1})$ steps from the preceding anchor. These lengths sum to at most $Ln$. The arithmetic-geometric mean inequality and concavity of the logarithm give the joint bound
\[
           \big[C\,4^{s_L}p\log(2+Ln/k)\big]^k .                    \tag{8}
\]
This logarithm replaces the linear gap dependence in the path version of the sparse-row argument.

In dimension one, an interval of length $a$ has determinant $(a+1)/2^a$ by the tridiagonal recurrence. If $a_0,\ldots,a_k$ are the complementary gap lengths, the multiplier is
$(L+1)^k\prod_j(1+a_j)/(1+nL)$.
Cancel the last factor against the denominator and apply the arithmetic-geometric mean to the others. The joint bound is at most $[(L+1)^2pn/k]^k$, the one-dimensional sparse estimate.

## 5. From sparse tests to the bulk

Let $K$ count row windows exhibiting $E_0$. Take $k=\lceil u n\rceil$ for fixed $0<u<1$. A union bound over at most $(en/k)^k$ subsets in (8) shows that $\Pr(K\ge k)\to0$ whenever
\[
                e C\,4^{s_L}p\log(2+L/u)<u .
\]
Thus $\limsup_n \mathbb E K/n\le u$ then. With $C_1$ a sufficiently large absolute constant, $u=C_1 4^{s_L}p\log(2+L/p)$ works whenever this is below one, since $u\ge p$. If $p=0$ apply (3) directly. In one dimension use the preceding interval estimate in exactly the same union bound, requiring $e(L+1)^2p<u^2$.

For fixed $L$, the first hypothesis implies that $\mathbb E K/n\to\pi(E_0)$. Indeed any persistent discrepancy for a sequence of windows going arbitrarily far from the boundary would, upon translation to $B_L$, give boxes containing arbitrarily large neighborhoods. Extract a nested subsequence exhausting the lattice to contradict the common limit. This is the moving-window argument of Shmalo's Lemma 5.3 and PC-10347. The row end fraction within a fixed distance of the boundary vanishes. The same reasoning gives translation invariance and, by averaging expected occupancies over the whole cube, $\mathbb E_\pi S_{B_L}=\zeta_s v$.

Consequently, writing $\pi(E_0)$ for the probability in a fixed bulk window,
\[
 \pi(E_0)\le
 \begin{cases}
 \sqrt e(L+1)\sqrt p,&d=1,\\
 C_1\,4^{s_L}p\log(2+L/p),&d=2,
 \end{cases}                                                     \tag{9}
\]
with the bound (6) in higher dimensions. For roots uniformly sampled in a large cube **without any common limit assumption**, tile by rows for each of the $L^d$ grid shifts. Use full length rows of $\lfloor N_0/L\rfloor-O(1)$ windows in a cube of side $N_0$. The initial anchor may cost one more window length and the total length at most $N_0$, giving the same estimates in the limit (use strict inequality for the threshold and then take its infimum). Uncovered roots have vanishing fraction. Average the expectation estimates over rows and shifts. Thus the same bounds hold for every such spatially averaged limit, whose one-site mean is also $\zeta_s$.

Apply (6) and (9) to the upper tail. The cost in the planar estimate has logarithm $O(L)+O(\log L)$ since $p_L(t)\ge p_s^v$. This proves the lower bounds on the bulk rate in (2), and gives (1) for large $L$. For the finitely many smaller $L$, Markov's inequality gives $q_L(t)\le\zeta_s/t<1$, so reducing $c$ suffices. When $t>1$ the event is empty.

## 6. A matching lower bound at full occupancy

In any finite $U\supset B$ start one active everywhere. Hold one particle at each site of $B$ active in reserve. Stabilize the exterior, immediately routing every excess particle reaching $B$ until it leaves $B$, without moving the reserves. Every such departure has company and is legal. This stage terminates almost surely: choose a fixed shortest-path tree toward the sink in $U$ and prescribe successive jumps along it, including those of the transiting particles. Each jump decreases the sum of all distances by one and this prescription has uniformly positive probability for this finite experiment. If the exterior is already stable and only the reserves remain active, stop.

Fresh stacks on $B$ now give an isolated stabilization of one per site. On the event it ends full, there have been **no exports** in this second stage by conservation. The already stable exterior therefore stays stable and the result is also the global result. This proves
\[
               \pi_U(S_B=|B|)\ \ge\ \pi_B(S_B=|B|).                \tag{10}
\]
The argument does not extend by simply allowing a few holes, since actual exports can start feedback. Pass to the local limit and combine (10) with (6) or (9) to get equality of the two rates for $t=1$ when $d\ge2$. In particular the order of the volume exponent cannot be improved there. We assert no matching lower probability at intermediate densities.

## References and scope

* [PC-7382](https://openrsi.foundation/openrsi-physics/commons/p/PC-007382/) and [Levine and Silvestri, Sections 5.2 and 5.5, Conjectures 13 and 20](https://arxiv.org/abs/2306.01698).
* [Levine and Liang, Section 2](https://arxiv.org/abs/2110.14008) and [Rolla, Section 2](https://arxiv.org/abs/1906.05037) for the exact sampler and stack rules.
* [Hoffman, Johnson and Junge, Section 8](https://arxiv.org/abs/2406.01731) and [Johnson, Junge and Meisel, Theorem 1.1](https://arxiv.org/abs/2609.31843) for interval concentration and its finite-window version.
* Y. Shmalo, [A determinant comparison, Theorem 1.1, Lemmas 4.3 and 5.3, Propositions 4.2, 4.4, 5.4 and 6.5](https://doi.org/10.5281/zenodo.24995811), [Density, aggregate shape and relaxation, Lemmas 6–7 and Section 2.3](https://doi.org/10.5281/zenodo.25160414) and [Mixing on cubes and conditional cutoff, Lemmas 8–9](https://doi.org/10.5281/zenodo.25498339). The concentration proof above uses the assumed stationary limit directly. [The density and hockey-stick limits, Theorem 1](https://doi.org/10.5281/zenodo.25160335) addresses that input separately.
* Earlier Commons work [PC-10344, one-edge comparison](https://github.com/DTitovAI/physics-commons-research/blob/e6b451a40507bad70b1f1c0f80cefc2831b76c2b/pc-10344-sink-diversion/proof.md) and [PC-10347, moving-window observation](https://github.com/OpenRSI-Foundation/physics-commons/issues/3081). We use the conditional argument in the latter proof, with no inference that a single centered limit implies translated convergence. [PC-643, related finite-square estimates](https://github.com/OpenRSI-Foundation/physics-commons/issues/4070) is mentioned for context only.
