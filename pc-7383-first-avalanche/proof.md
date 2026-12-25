# The first superlinear avalanche of activated random walk on a torus

## 1. Claim and proof structure

Fix $d\ge2$ and $0<\lambda<\infty$. Use the nearest-neighbor torus $V$ of side $L$ and size $N=L^d$. Write $\rho$ for the infinite-lattice Poisson fixation threshold. Stabilize after each independent uniform addition from empty. Let $U_k$ count jumps after addition $k+1$, and $\tau_f$ be the first $0\le k<N$ with $U_k\ge f(N)$, or infinity.

**Theorem.** The answer to PC-7383 (Levine and Silvestri, Conjecture 21) is yes. In fact
\[
                   \tau_f/N\longrightarrow \rho
              \quad\text{in probability}
\]
for every positive deterministic $f$ with $f(N)/N\to\infty$ and $\log f(N)=o(N)$. In particular take $f(N)=N^2$.

Here is the key supercritical estimate. For any fixed $\alpha>\rho$ with $\alpha\le1$, there is $c>0$ such that from **any deterministic all-active placement** of $m\in[\alpha N,N]$ particles, except with probability $e^{-cN}$, every site makes more than $e^{cN}$ departures before stabilization, for all large $L$. Uniformity means a supremum of probabilities, without simultaneous coupling of every placement.

We deduce it by exposing the number of departures at only one pinned site, using a comparison for its complement. We give the finite-volume inputs in detail below. The wired cube limit and its fixed-tolerance amplification are due to Shmalo. We use the partition comparison of PC-10344 to give a shorter route to the qualitative limit, followed by Shmalo's amplification. The companion PC-12565 proves the subcritical estimate. The proof of that estimate is included by reference in Section 7.

## 2. Finite comparisons

Use independent stacks at vertices with sleep probability $p=\lambda/(1+\lambda)$, a uniform jump otherwise. A lone particle can sleep, a sleep attempt with company is ineffective, and an arrival wakes a sleeper. By the stack abelian property and least action (Rolla, Section 2), the legal stabilization and counts are order independent and successive inputs can be advanced to the beginning. On the torus at mass at most $N$, stabilization occurs almost surely since from any state there is a positive probability path routing excess to holes and sleeping all remaining actives. In a finite killed network assume the jump matrix $P$ has accessible absorption from every site. Routing all particles to absorption is then possible.

Write $\pi_U$ for the law from one active per site on a killed network $U$, and $S_U$ for its final mass. This is the stationary law of Levine and Liang. Extra active particles can first be routed out with company, leaving fresh stacks. For arbitrary active input the final count is stochastically at most $S_U$. Indeed augmentation by active particles increases the total stochastically, by forcing only the extras out using acceptable moves through sleep instructions, then stabilizing the original actives. Least action bounds the legal exit count by the acceptable exit count. Augment to at least one active per site.

We use stochastic superadditivity of $S$ under partition into blocks with jumps across the partition killed, as proved in PC-10344. To recall the argument, divert a single edge at $a$ to absorption. Interpolate using the original instructions through index $j-1$ at $a$, a marked jump to $y$ at index $j$, and the diverted kernel $Q$ thereafter. Other rows agree. Let $F(y)$ be the probability of a fixed final count upper-tail event. For each $z$, postpone $z$ while any other site is active. If the mark is reached and temporarily sent to absorption, $z$ is then empty or active, since an earlier successful sleep there would have ended stabilization. With delivery to $z$, acceptably force the extra particle through its first jump. This leaves the background unchanged up to the delivery of this jump. Fresh suffixes, least action and order independence give $F(z)\ge\sum_w Q(z,w) F(w)$, including the sink. The same prehistory schedule works for the entire row. Histories missing the mark contribute equally. Absorption implies $F(z)\ge F(\partial)$. Thus restoring instruction $j$ from diverted to original law increases each tail. Let $j\to\infty$ using almost sure finite stabilization and then cut edges successively. The fully cut counts are independent. This concerns totals only.

## 3. A block cost and partially active blocks

We spell out the counting used here from Shmalo's signed balance and block comparison. Use only jumps as arrows, with each preceding run of sleep attempts attached to the arrow. The arrows are independent with law $P$, including the missing mass sent to the sink. Write $I(v)$ for all internal arrivals from prefixes of lengths $v$, and $D_J=\det(I-P_{JJ})$ with $D_\emptyset=1$. The probability that one arrow per vertex in $J$ has no cycle internal to $J$ is $D_J$ by inclusion-exclusion on disjoint directed cycles.

For any integer source $a$, possibly signed,
\[
              \sum_{v\ge0}\Pr\{v=a+I(v)\}\le D_U^{-1}.          \tag{2}
\]
Whenever a coordinate of $a$ is positive consume its next arrow and move a unit along it, cancelling a deficit at a negative site or removing it at the sink. Every solution must include that arrow. Subtraction gives a bijection of solutions with the updated equation. Eventually there are no positive coordinates. A nonzero remaining deficit makes the equation impossible by summation. Otherwise the expected number is that for zero source, say $H$, by fresh tails. Equality with $H$ holds for all nonnegative sources. At source one everywhere, routing to exit gives the unique solution with acyclic last arrows. Last-arrow times must increase along such edges in the routing. Any other solution extends it by balanced prefixes whose nonempty support has its last arrows inside the support, forcing a cycle. Deleting one last arrow everywhere leaves a balance with nonnegative source equal to the arrivals of the deleted arrows. Conversely appending any such acyclic family restores a solution. At fixed lengths the weights factor, so $1=D_U H$.

Partition $U$ into blocks. For any batch of active inputs, replay each block with the actual imports from other blocks advanced to its start and exports killed. This preserves the internal instructions used and the final bits by local commutation. In each replay use first a routing of excess above one per site, then ordinary stabilization. Call a block good when every vertex sent a first-stage arrow. For a specified subcollection $\mathcal G$ of blocks and remaining vertex set $D$, and an event $E$ on the final bits of the specified blocks,
\[
 \Pr(\text{all prescribed blocks good}, E)
 \le 2^{|D|}\frac{\prod_{B\in\mathcal G}D_B}{D_U}
               \left(\bigotimes_{B\in\mathcal G}\pi_B\right)(E). \tag{3}
\]
In particular for stationary input we can use all blocks with no goodness condition by starting with two active particles per site.

Indeed sum over fixed guesses of the imports $k$, retaining only consistency with the cross-block exports. Fix the residual first-stage configuration $T$, which is one active throughout good blocks and zero or one elsewhere. For a fixed trial after the routing, fresh second-stage stacks give a distribution of bits and second-stage cross arrivals $h$ depending just on $T$. If $v$ are the first-stage jumps then
\[
              k=h+I_{\rm cross}(v),\qquad v=b-T+h+I(v)
\]
where $b$ is the original batch. Thus $h,v$ and the arrow prefixes already determine the guess. Use a deterministic routing rule. Within each good block the last first-stage arrows have no internal cycle since a sender retains one and a later internal arrival forces a later departure. Delete these arrows at the good sites, and drop all constraints except the residual signed balance. By (2), with source $b-T+h-\mathbf1_{U\setminus D}$ plus arrivals of the deleted arrows, the cost is at most $1/D_U$ times the product of the deleted-family weights summed over the allowed families, namely $\prod_{B\in\mathcal G} D_B$. Sum out the second-stage data and the at most $2^{|D|}$ choices for $T$. This proves (3) without conditioning on the realized imports.

## 4. Wired density

Let $Q_s$ be a lattice cube of side $s$. We verify the input
\[
                      S_{Q_s}/s^d\ \xrightarrow{\Pr}\ \rho .     \tag{4}
\]
For any fixed $q<\rho$ the expected exit mass from Poisson input is $o(s^d)$ by Rolla and Tournier, Proposition 10. Thus the liminf of the mean stationary density is at least $\rho$. Tiling with a sufficiently large fixed side, stochastic superadditivity and the bounded independent sum inequality give an exponentially small lower tail at every fixed density below $\rho$.

Suppose some fixed cube has mean stationary fraction greater than $\rho$. Fix
$\rho<q<q'<b$ below that fraction. By the same tiling argument there is $\kappa>0$ with
$\Pr\{S_{Q_l}<b l^d\}\le e^{-\kappa l^d}$
for every large $l$. Start instead from independent Poisson counts of mean $q$ in a much larger wired cube $U$ made of $K$ side-$l$ blocks. Its total mass is at most $q'|U|$ with probability tending to one.

For each fixed $l$, the fraction of blocks that are not good tends to zero in probability as the host side tends to infinity. Here are details of the order of limits. Couple on the infinite lattice. In increasing killed cubes the jumps at any fixed vertex tend almost surely to infinity by supercritical activity and the stack criterion (Rolla, Theorems 2.7 and 2.13). This forces arbitrarily many imports to the fixed block. Indeed its original input is finite, and almost surely all bounded guesses for the imports have finite replay lengths. For the excess-routing phase in this block, if some vertex sends arbitrarily many jumps along a sequence of guesses, all of its internal neighbors receive arbitrarily many, since the stacks almost surely use every possible direction with positive limiting frequency. They keep at most one and must also send arbitrarily many. An unbounded total input forces such a vertex along a subsequence by summing departures. Connectedness therefore excludes any sequence of unbounded imports with bad routing. This is a pathwise statement on a fixed block. For a uniform interior bound, compare jumps to those in a translated fixed surrounding cube of large radius, using monotonicity. The block has an almost surely finite random jump threshold forcing goodness, obtained by taking the maximum replay length over its finitely many bad import vectors (or zero if none). No independence between this threshold and the surrounding cube is needed. The proportion of boundary blocks vanishes for each fixed radius. Averaging and Markov's inequality give the assertion.

Under the product law for any $K'\ge(1-\eta)K$ such blocks, total mass at most $q'|U|$ requires at least $(1-\eta-q'/b)K$ blocks below $b l^d$. For small fixed $\eta$ this costs at most
$2^K \exp[-\kappa(1-\eta-q'/b)|U|]$.
Use (3) and sum over at most $2^K$ choices of prescribed blocks. The logarithm of the additional factor in (3), divided by $|U|$, is at most $O_d(\eta)+o_l(1)+o_{|U|}(1)$. Indeed
\[
 |Q_s|^{-1}\log D_{Q_s}\ \longrightarrow\
 -\sum_{j\ge1}\Pr_0(X_j=0)/j
\]
for the free simple walk $X$, by the trace series, the vanishing boundary fraction at fixed time and the summable majorant $C_d j^{-1-d/2}$. The point probability bound follows by Fourier inversion near the two points of absolute eigenvalue one for the simple walk symbol on the frequency torus. Choose $\eta$ small, then $l$ large and fixed, and finally let the host grow. The result tends to zero, contradicting the preceding high-probability event. Thus every cube mean is at most $\rho$. The lower tail and this mean bound imply (4), for example by taking expectations of the positive and negative parts of the deviation.

## 5. Amplifying a fixed error

For each fixed $\epsilon>0$ we need
\[
             \Pr(S_{Q_s}>(\rho+\epsilon)s^d)\le e^{-c_\epsilon s^d}
             \quad\text{for large }s.                           \tag{5}
\]
This is the upper half of Shmalo's Theorem 1 after (4). We include the argument because direct cutting at adjacent faces can cost too much.

Tile $U=Q_s$ by complete side-$(l+1)$ tiles, taking the lower side-$l$ cell in each. Retain a concentric core of side $l-2w$ in each cell, with $w=\lfloor\gamma l\rfloor$, $\gamma>0$ small. Denote the union of cores by $C$, the collars by $W$, and the rest by $\Gamma$. Trace the walk on $E=C\cup\Gamma$ through the collars, with kernel
\[
       Q=P_{EE}+P_{EW}(I-P_{WW})^{-1}P_{WE}.
\]
If $Z$ is the stationary total for this kernel, then $Z\le_{\rm st}S_U\le_{\rm st}Z+|W|$. Indeed encode each run before a jump by the bit that at least one sleep is attempted. At total input $i\ge1$ a site sends $i-\xi_i$ jumps with this bit $\xi_i$. For zero input it sends zero. This response is nondecreasing in $i$ and the legal jump vector is the least solution obtained by advancing arrivals, or by iterating the responses from zero. Increasing bits thus decreases exits. With collar bits all zero, move their initial particles to $E$ or out, and route extras on $E$ with company. With collar bits all one each collar vertex keeps one and routes all excess. In both cases independent jumps traced through the collars give fresh trace arrows. The same argument in one isolated cell shows that the stationary total $Y$ of its traced core satisfies $Y\le_{\rm st} S_{Q_l}$. This trace is exactly the restriction of $Q$ to that core, since leaving the cell requires reaching the grid or being killed.

Apply (3) for stationary sampling on $E$ to all cores and one block $\Gamma$. By Schur complements and separation of different cells the determinant ratio is
\[
                  \frac{D_{\Gamma\cup W} D_{C\cup W}}{D_U D_W}.
\]
Its logarithm is at most $C_d |U|w^{-d}$. In the trace expansion of the logarithm only loops hitting both $\Gamma$ and $C$ survive. Such a loop moves at least $w/2$ from its starting point. In $2j$ steps the free probability of return with such a displacement is at most $C j^{-d/2}\exp(-c w^2/j)$. Split into halves, reverse the second if necessary, use the bounded-increment maximum inequality on the half with the displacement and the free point bound on the other. Odd returns vanish. Sum with weights $1/(2j)$, for example on dyadic scales.

Let $\theta=\min(\epsilon/10,1/20)$. Choose $\gamma$ small, $l$ sufficiently large and then $s$ large so that $|\Gamma|+|W|\le 2\theta |U|$. For $k$ full cells the log cost is at most $C_{d,\gamma} k$. The chance $p_l$ that $Y>(\rho+\theta)l^d$ tends to zero by (4). If fewer than $\theta k$ cores exceed the threshold, the total including the grid and collars is at most $(\rho+4\theta)|U|$. Hence the upper probability is at most
$\exp(C_{d,\gamma}k)2^k p_l^{\theta k}$.
Choose $l$ large and fixed to make this at most $e^{-k}$. Since $k$ is proportional to $|U|$ this proves (5).

## 6. Pinning a single site

Fix $o\in V$. Let $D=V\setminus\{o\}$ with jumps into $o$ killed. By translating take $o$ to have all coordinates zero. Then $B=\{1,\ldots,L-1\}^d$ has exactly the ordinary killed cube kernel on restriction and $r=|D\setminus B|=O_d(L^{d-1})$. Apply (3) in stationarity with $B$ and singletons. Its ratio is $D_B/D_D$. This has logarithm $O_d(r\log N)$: indeed the Schur complement of the $B$ block of $I-P_{DD}$ is positive with every eigenvalue at least $c_d N^{-2}$. Extend functions by zero at $o$, telescope from each site to $o$ along a path of length at most $N$, apply Cauchy-Schwarz and sum to get the same lower bound on the full matrix by its Dirichlet form. Minimizing that form over the coordinates of $B$ gives the bound on the Schur complement, of size $r$. Its determinant is $D_D/D_B$.

Thus by (5), uniformly for $m\ge\alpha N$, $\alpha>\rho$, and large $L$,
\[
        \Pr(S_D\ge m-1)
        \le \exp(O_d(r\log N))\Pr(S_B\ge m-1-r)
        \le e^{-bN}                                            \tag{6}
\]
for some $b>0$, since $m-1-r\ge(\rho+(\alpha-\rho)/2)|B|$.

Expose the list of jump destinations from $o$, independent of stacks in $D$. For each deterministic $j\ge0$, give $D$ the original actives there plus the first $j$ destinations as additional actives, killing exits to $o$. If actual departures from $o$ equal $j$, this replay produces exactly the restriction of the final configuration, so retains at least $m-1$. This follows by advancing those imports, without conditioning the interior stacks on the count. Domination in Section 2 and (6) give, for any integer $J\ge0$,
\[
             \Pr\{u_o\le J\}\le (J+1)e^{-bN}.                   \tag{7}
\]
The estimates are uniform even for a pile at $o$. Take $J=\lfloor e^{bN/3}\rfloor$ and a union bound over all sites. This proves the supercritical estimate. The zero-departure case also bounds the probability of missing a site, used in the separate PC-7384 application.

## 7. Crossing the threshold

For precision, the input from the companion **PC-12565**, *A linear budget for subcritical activated random walk on the discrete torus*, Theorem (1), is that for every fixed $0<t<\rho$,
\[
            \Pr\{\textstyle\sum_{k=0}^{\lfloor tN\rfloor} U_k> C_t N\}
                        \le C_t e^{-c_t L^{1/16}} .
\]
The accompanying submission links its proof. It uses only a lower bound on wired mass from the exit criterion and partition comparison, so there is no circular dependence. Here is also a direct derivation of the weaker bound needed for the lower crossing, with the local details spelled out in Sections 3–4 of that proof.

Use Poisson initial counts of mean $q\in(t,\rho)$, stopping at stabilization or the first jump count $\lceil H_*\rceil$ at a site, where $H_*$ is a large constant times $L^2$ chosen so $\lfloor a\sqrt{H_*}\rfloor\le L/10$ for small fixed $a$. For a site of height at least $H$ with all counts at most $(1+\delta)H$ within radius $R+1$, $R=\lfloor a\sqrt H\rfloor$, the single-center estimate is $C e^{-c\sqrt R}$ for large $H\le H_*$. To see the mechanism, use the lazy walk killed outside the radius-$R$ cube with kernel $K$, $n=R^2$, $g=\sum_{j<n}K^j\delta_x$ and $h=\sum_{j<n}(n-1-j)K^j\delta_x$. The mass identities with these weights respectively force current $g$-weighted density at most $q+O(\epsilon+\delta/a^2)$ and weighted mean deficit from $(1+\delta)H$ at most $O((\delta+a^2)H)$. Local martingale errors are $O(\epsilon n)$ and $O(\epsilon n^2)$ with failure $C e^{-cR}$ since the squared range budgets are $O(HR)$ and $O(H n^2 R)$. On side-$\lfloor\sqrt R\rfloor$ cells where all but an $\epsilon$ fraction sent $H/2$ jumps, advancing imports and completing the prefix gives density at least $\rho-3\epsilon$ except with probability $Ce^{-c\sqrt R}$ by the wired lower tail and the killed-walk lifetime estimate. The boundary count enumeration is subexponential in the cell volume. Dropping an arbitrarily small fixed fraction of the earliest times makes $g$ flat to vanishing total error on these cells. Choosing $\epsilon$, then $a$, then $\delta$ sufficiently small gives the contradiction.

Take geometric levels of ratio $1+\delta$ ending at $H_*$. The cap event costs at most $C N e^{-c\sqrt L}$ by the single-center estimate. Otherwise from each high vertex move to a higher level within its enlarged cube until reaching a qualifying center. The sum of step distances is $O(R)$ in terms of the final radius. A center contributes at most $C R^{d+2}$ to the total. The expected **stopped total restricted to no cap** is thus bounded by $CN(1+\sum_R R^{d+2} e^{-c\sqrt R})=O(N)$ over the geometric levels. Markov's inequality and containment of the first $\lfloor tN\rfloor+1$ uniform locations in the Poisson list with high probability suffice for the lower crossing.

Hence the probability of any $U_k\ge f(N)$ through $\lfloor tN\rfloor$ tends to zero. Conversely take $\rho<\alpha<1$ and $m=\lceil\alpha N\rceil$. Such a choice is possible by Asselah, Forien and Gaudillière. Batching all $m$ inputs identifies the total number of jumps with $\sum_{k=0}^{m-1}U_k$. Conditional on the initial locations the supercritical bound applies. With probability tending to one some $U_k$ in this range is at least $e^{cN}/N>f(N)$. Letting $t$ increase to $\rho$ and $\alpha$ decrease to $\rho$ proves the theorem, including vanishing probability of an infinite crossing time. There is no assertion at exactly the critical density or of exponential cost for a **prescribed** postcritical insertion.

## References and scope

- [Physics Commons PC-7383](https://openrsi.foundation/openrsi-physics/commons/p/PC-007383/) and [L. Levine and V. Silvestri, Section 6](https://arxiv.org/abs/2306.01698), Conjecture 21. The upper side of their Question 22 is different.
- [L. T. Rolla, Section 2](https://arxiv.org/abs/1906.05037), [L. T. Rolla and L. Tournier, Proposition 10](https://arxiv.org/abs/1507.04732), [L. Levine and F. Liang, Theorem 1](https://arxiv.org/abs/2110.14008).
- [Y. Shmalo, The density and hockey-stick limits, Theorem 1](https://doi.org/10.5281/zenodo.25160335) and [Density, aggregate shape and relaxation, Theorem 1, Lemmas 6–7 and Section 2.3](https://doi.org/10.5281/zenodo.25160414). These are preprints. The signed balance, block costs and collar amplification above are adapted from them. The wired density conclusion is prior work.
- [PC-10344, issue 7470](https://github.com/OpenRSI-Foundation/physics-commons/issues/7470) for diversion, [PC-12562, issue 5253](https://github.com/OpenRSI-Foundation/physics-commons/issues/5253) for related wired bounds, and the companion PC-12565 for the subcritical theorem. The new supercritical transfer here uses one pin and one scalar departure count.
- [A. Asselah, N. Forien and A. Gaudillière](https://arxiv.org/abs/2210.04779) for strict subunit criticality and earlier torus slow-phase bounds. See [C. Hoffman, T. Johnson and M. Junge, Proposition 8.12](https://arxiv.org/abs/2406.01731) for the cycle transition and [B. de Lima, L. Rolla and C. Terra, Theorem 1](https://arxiv.org/abs/2408.07049) for the high-density ring.
