# From the spatial capacity to fixation for the stochastic sandpile on the line

**Denis Titov (DTitovAI) · PC-91686**

**Theorem.** Use independent fair jumps of the two grains at every toppling. With i.i.d. Poisson loads of mean $\mu$, the sandpile on $\mathbb Z$ fixates almost surely for $\mu<\rho$ and has fixation probability zero for $\mu>\rho$, where $\rho$ is the single-source limit in [S]. In particular
$$
\mu_c=\rho=\sup_{m\ge1}\frac{\mathbb E D_m}{m}.
$$
This answers [S, §9, question 1] and, using [S, Theorem 8], the density comparisons in [C, Conjectures 5.5 and 5.6]. Indeed the stationary density on the interior is bounded by one, so its convergence in probability in that theorem gives convergence of its mean as well. No assertion at equality is needed.

**Stronger statement.** Let the initial loads be stationary ergodic, nonnegative integer-valued, independent of the jump stacks, with finite mean $\mu$. Below $\rho$ the same fixation conclusion holds. Above $\rho$ the nonfixation conclusion holds if, conditional on all other initial loads, the load at zero has unbounded support almost surely. In particular this works for every i.i.d. load law with finite mean and unbounded support. There is a simple reason for the restriction above threshold. I.i.d. bits of mean strictly between $\rho$ and one need never topple.

**Prior work and the precise contribution.** There is also a short indirect route for Poisson data. The theorem stated in [T] gives $t_m(a)/m\to\mu_c$, whereas [S, Theorem 8] gives $t_m(a)/m\to\rho$ using [I]. Both times are worst-case total variation at fixed $0<a<1$ on $1,\ldots,m-1$ with both sinks included among the $m+1$ equally likely drive sites. Taking the two results as inputs gives equality by uniqueness of the limit. See also [K] on cutoff and the stationary mass. We make no claim of priority for this implication. In particular [T, §3] already gives the subcritical comparison for its spatial score.

Here we give a **direct ray obstruction**, also for non-Poisson data, without using a mixing-time theorem or the proofs in [T,K]. We use the single-source identification [S, Theorem 1] as an input. Below we specify its stationary score $D_m$ and the row facts used from [S]. The difficulty in the converse is that an odometer at the origin could be chosen using the entire environment and have no moment bound. We exclude **all** large starting counts at once by a summable comparison on geometric scales.

## 1. Rays and signs

Give each site an independent stack of ordered pairs of independent fair directions. Use one pair per toppling. For the Poisson case see the stack characterization and zero-one law [F, §2.1, Lemma 2.1]. Here are the details needed also for other initial laws.

* A sitewise finite nonnegative integer array of proposed toppling counts giving final formal heights at most one bounds every finite legal sequence, even if some formal heights are negative. Indeed, the first site about to exceed its count has received at most the proposed incoming particles. This argument applies to the clock construction too. Up to any fixed time and site, there is almost surely no infinite backwards chain of earlier neighboring clock rings. Indeed the union bound for length $j$ by time $t$ is at most $(3t)^j/j!$ by counting ordered rings of the independent Poisson clocks. Thus any excess would trace back to an impossible first excess.
* On fixation the actual counts are finite and give stable heights, since each site rings infinitely often and it and its neighbors eventually stop toppling.
* The joint law with independent stacks and clocks is shift ergodic (the independent i.i.d. factor is mixing). Hence the translation-invariant fixation event has probability zero or one. Positive probability of an array suffices for fixation, and positive probability of its impossibility excludes it. Stationary ergodicity also gives the mean limit along both rays. Below we condition on a load realization with these two limits, using independence of the stacks.

Write $\eta_i$ for the loads on a ray indexed by distance $i=1,2,\ldots$ from the origin. Read **away** from zero. For proposed counts at $i$, let $(r_i,v_i)$ count emissions toward zero and away from zero respectively. Thus the first coordinate is in the direction of the already processed site. Write $v_0$ for the number sent from the origin to this ray. Set
$$
 q_i=r_i-v_{i-1},\qquad
 s_i=q_i-q_{i-1}+a_i,\qquad
 a_i=\eta_{i-1}\ (i\ge2).
 \tag{1}
$$
Here $s_i$ is the formal final height at site $i-1$ for $i\ge2$, by conservation at that site. At the origin the height is $\eta_0+q_1^++q_1^-$, with one flux from each ray. The starting values $q_0,a_1$ in (1) can be used to impose a separate first-step bound. For example, with $q_0=a_1=0$, any ray with $q_1\le0$ satisfies $s_1\le1$.

## 2. Stationary rows and a summable estimate

A real row is the ordered list of pairs of direction counts after $0,2,4,\ldots$ individual emissions. A stationary row as in [S, §3] uses a two-sided sequence. Mark a first-coordinate step arriving at a fixed integer level, use independent fair directions on both sides, and retain endpoints of one independent fair parity of the step index. An additive translation of the second coordinate is allowed. Use independent rows. At the first retained point reaching or passing an integer target $k$ in the first coordinate, the overshoot is Bernoulli of parameter $1/4$ and subsequent pairs are fresh [S, Lemma 2]. Indeed at the step reaching $k$ the parity is fair. If it is wrong, one more fair step is taken. The gaps between successive first-coordinate steps are independent geometric numbers of second-coordinate steps with mean one and variance two. In a real row at $k\ge0$ the overshoot probability is $(1-(-1/3)^k)/4$ by the renewal recursion with positive jumps $1,2$ of probabilities $2/3,1/3$ [S, (1)].

Given integer $(q_0,v_0)$, choose one point per row subject to (1) and $s_i\le1$. On $m$ stationary rows with $a_i=0$ and zero starting data, the maximum $q_m$ is $D_m$ of [S]. More generally, for arbitrary fixed integer loads $a_i$ and starting data, the maximum of $\sum_{i=1}^m s_i$ has **the same law**. We give details since the random initial loads matter here.

A score in $\{0,1\}$ is always possible at each step since a row cannot miss two consecutive levels. Every path with nonnegative total score has $1-m\le s_i\le1$. Thus the maximum can be found by a finite tree search, retaining all endpoints for each such score. In row $i$ the targets are
$$
 v_{i-1}+q_{i-1}-a_i+s_i.
$$
Start the row at the least proposed target. Its overshoot and subsequent pairs determine the entire transition up to a common translation of the outgoing second coordinates. All flux differences are differences of accumulated scores. Thus a common shift of incoming second coordinates, a common shift of flux, or a change in $a_i$ merely translates the targets. Induction gives the claimed law, including when each stationary row's second-coordinate origin is chosen using that row and independent row-specific randomness. This is the translation argument of [S, §3], here with offsets. It applies conditional on the entire independent load sequence. Also, two ordered paths can be joined as in [S, Lemma 6]. If $v_{i-1}^A\le v_{i-1}^P$ and $v_i^A>v_i^P$ on a common ordered row, take $A$ through $i-1$ and $P$ from $i$ on. At $i$ the new flux is between $q_i^P$ and $q_i^A$, since $r_i^A\ge r_i^P$. Both affected upper constraints hold, and the terminal flux is at least that of $P$.

**Dyadic lemma.** For every fixed positive integer $b$ and $\lambda>0$,
$$
 \sum_{j\ge0}\Pr\{D_{b2^j}>(\rho+\lambda)b2^j\}<\infty. \tag{2}
$$
Put $X_j=D_{b2^j}/(b2^j)$ and $m_j=\mathbb E X_j$. Optimize on the first half and continue optimally on the next independent half, breaking ties using only the first half. Translation invariance gives a coupling $X_{j+1}\ge Y_j$, where $Y_j$ averages two independent copies of $X_j$. All these scores are in $[0,1]$. Thus $m_j$ increases, $m_j\le\rho$ by [S, Theorem 1], and
$$
 \operatorname{Var}X_{j+1}
 \le \tfrac12\operatorname{Var}X_j+2(m_{j+1}-m_j),
$$
by $X_{j+1}^2-Y_j^2\le2(X_{j+1}-Y_j)$. Summing gives summable variances, proving (2) by Chebyshev. In particular we do not need a rate for the approach of the mean to $\rho$.

## 3. Below the threshold

Take $\mu<\rho$ and fix $m$ with $\mathbb E D_m>m\mu$. Suppose a ray enters a block of $m$ real rows with flux $Q$ and second coordinate $v\ge0$. Let $H$ be the sum of the $m$ loads in (1). If $Q-H-m^2\ge B\ge1$, every target in the finite search above is at least $B$ because the most negative cumulative score over a prefix is bounded below by $-m^2$, and real second coordinates are nonnegative. The optimum on these rows can be coupled to a stationary optimum with mismatch probability at most $m3^{-B}/4$. Indeed, at each least proposed target couple the overshoots and use common subsequent pairs. Up to mismatch the relative trees agree. This is the real-row comparison of [S, Lemma 4], with the load subtracted. It is conditional on the incoming data and the loads, using fresh rows in the block.

Initialize the rays through row $L+1$ with $q_1=-\eta_0$ on both sides and $q_{i+1}=q_i+1-\eta_i$ for $1\le i\le L$. The origin height is then $-\eta_0$. This finite prescription has positive probability. To realize it, use a sufficiently large common count $v_0$ at zero, require one emission each way in every used pair there and in the prefix, and recursively use $v_i=v_{i-1}+q_i$ pairs at site $i$. All the prescribed counts are nonnegative for large enough $v_0$.

For the remaining blocks, $j\ge1$, couple to reference scores $D^{(j)}$ and on agreement choose a maximizing real path. The reference scores are i.i.d. with law $D_m$ since their conditional distribution is constant given earlier blocks and the loads. They can be continued with that law if the procedure stops. Write $H_j$ for the successive block load sums starting with site $L+1$. For sufficiently small fixed $c>0$, with probability tending to one as $L\to\infty$, the following inequality holds for every $j\ge1$.
$$
 q_{L+1}+\sum_{\ell<j}(D^{(\ell)}-H_\ell)-H_j-m^2
 \ge B_j=\lfloor c(L+j)\rfloor.
$$
Indeed the left side is
$$
 -\eta_0+L+\sum_{\ell<j}D^{(\ell)}-\sum_{i=1}^{L+mj}\eta_i-m^2.
$$
Its deterministic linear terms are $(1-\mu)L+(\mathbb E D_m-m\mu)j$ up to a constant. The error is $o(L+j)$ uniformly as $L\to\infty$ by the two mean limits, using one reference i.i.d. sequence to evaluate the probability for each $L$ (the finitely many small $j$ cause bounded error). Both slopes are positive. At the first mismatch for which the bound holds up to that block, the incoming flux is still the reference flux. The union bound costs at most $\sum_{j\ge1}m3^{-B_j}/4=o(1)$, by conditioning before each block, without conditioning its score on the infinite good event. Thus after the finite initialization both rays can be continued with positive probability, for every such fixed load realization. Section 1 proves fixation.

## 4. Uniform row comparisons

We give some details about error probabilities in the estimates used next. Fix a large integer $N$ and a horizon $KN$, with $K$ fixed. All row estimates will be needed on only a bounded number of deterministic grids, independent of $N$ in cardinality.

Couple real and stationary rows at $B=\lceil 5\log_3 N\rceil$ as in [S, §6.1]. Couple the overshoots, sample the histories conditional on them, share future pairs and align the second coordinates at the crossings even in case of mismatch. Use independent couplings over the rows. Outside a probability at most $KN3^{-B}/4$, all real points with $r\ge B$ are stationary points. No estimates below condition on this agreement. Denote by $V(k)$ the stationary second coordinate at the first retained point with first coordinate at least $k$. For every integer $k$,
$$
 |\mathbb E(V(k)-k)|\le 3,\qquad
 \mathbb E[(V(k)-k)^2]\le C(1+B+|k|). \tag{3}
$$
For (3), see [S, (8)]. The anchor at $B$ is the real second count at first crossing, with mean in $[B,B+1]$ by stopped fair differences and squared error $O(B+1)$ by their second moment. The stationary gaps between levels $k$ and $B$ add a centered sum of variance $2|k-B|$ after subtracting the signed displacement, plus at most two parity adjustments of size one.

We also use real upper and lower comparisons. Let $G_\ell$ be the number of second emissions just before the $\ell$th first emission since the preceding first emission (or stack start). For integer $k\ge0$, write
$$
 L(k)=\sum_{\ell=1}^kG_\ell,\qquad U(k)=\sum_{\ell=1}^{k+1}G_\ell .
$$
Then $r\ge k$ implies $v\ge L(k)$, and $r\le k$ implies $v\le U(k)$. Both maps are nondecreasing, with respective means $k,k+1$ and variances $2k,2(k+1)$. This uses the individual steps inside each pair, without changing the set of allowed counts.

Here is the precise error convention. For any fixed tolerance $\varepsilon>0$ we can use all of the following estimates through time $KN$ with error at most $\varepsilon N^2$ each, outside probability $O_\varepsilon(1/N)$ for each fixed grid. The constants can depend on the fixed parameters.
* If a real path starts at $v_0\le w$ and has $q_i\le b_i$, it satisfies
$$
 v_t\le w+\sum_{i=1}^t b_i+\varepsilon N^2 \tag{4}
$$
for as long as the assumptions hold. Here $w=O(N^2)$ and the deterministic integer controls $|b_i|=O(N)$. The reverse bound with minus error holds for $v_0\ge w,\ q_i\ge b_i$.
* A single stationary path choosing the first crossing of $k_i=v_{i-1}+b_i$ in row $i$ has
$$
 \left|v_t-v_0-\sum_{i=1}^t b_i\right|\le\varepsilon N^2 \tag{5}
$$
for predictable integer $b_i$ bounded by $O(N)$, with $v_0=O(N^2)$. Independent loads may be revealed in advance.

Indeed, iterate $W_i=U_i(W_{i-1}+b_i)$ from $W_0=w$ for the upper bound. At a negative target no path under comparison can continue, since $r_i=v_{i-1}+q_i\ge0$. For the lower bound use $L_i$ with target rounded up to zero if negative. This only adds a nonnegative drift correction. The comparison is by induction, even for a path chosen with foresight. For (5) iterate $V_i$. In all three recursions stop on first leaving $[-C_0N^2,C_0N^2]$. Up through the exit step the sum of centered row errors is a martingale with total second moment $O_{C_0}(N^3)$ by (3) or the geometric variances. Its maximum absolute value exceeds $\varepsilon N^2/2$ with probability $O_{\varepsilon,C_0}(1/N)$. Other than lower truncation, the total bias has absolute value at most $3KN$. In the lower recursion the deterministic update is $x\mapsto\max(0,x+b_i)$. From nonnegative $x$ it increases by at most $|b_i|$. Thus a sufficiently large fixed $C_0$ prevents exit on this good event, by summing the increment bounds. This proves (4) and (5). Unused steps may be stopped or given bounded controls. The estimates require no independence between different comparisons.

## 5. Above the threshold

Suppose $\rho<\mu\le1$. We prove the following obstruction for a single ray, using $q_0=a_1=0$. Almost surely there is a finite random bound on **all** $v_0\ge0$ for which real rows admit an infinite path with
$$
 q_1\le0,\qquad s_i\le1\quad(i\ge2). \tag{6}
$$
The bound is a function only of the ray away from zero. In particular it is measurable, since the exclusions below use finite prefixes and countable searches.

Set $\gamma=(\mu-\rho)/2$, choose integers $D>512/\gamma$, $K>8/\gamma$, and use
$$
 h=2^j,\qquad N=Dh,\qquad T=KN.
$$
Conditional on a fixed typical off-origin load sequence as in Section 1, we exclude $N^2\le v_0\le4N^2$ with summable failure probabilities in $j$. Write $A_t=\sum_{i=1}^t a_i$. Throughout the comparison use
$$
 |A_t-\mu t|\le h\quad(1\le t\le T),
$$
which holds for all sufficiently large $j$ by the ray mean limit, since $T/h=KD$ is fixed and $a_1=0$. Couple the rows through $T$ as above. Also require that every real point with $r<B$ has $v\le h$ in these rows. This fails with summable probability by $v\le U(B)$ and the exponential moment of a geometric gap (take a fixed exponent in $(0,\log 2)$ and a union bound). In (4) and (5) take $\varepsilon N^2=h^2/8$.

**Small first counts cannot occur early.** Suppose a path (6) has $r_t<B$ for some $t\le N/8$. Then $v_t\le h$. Since $q_{t+1}\ge-v_t$ and each flux increment is at most one,
$$
 q_i\ge-h-(t+1-i)\ge -\lceil N/4\rceil,\qquad 1\le i\le t.
$$
Apply the lower comparison (4) with $w=N^2$ and this constant lower control. It gives $v_t\ge N^2-t\lceil N/4\rceil-h^2/8>h$ for large $N$. Hence the first $h$ rows and indeed all rows through $N/8$ are aligned.

**Catch every starting count with a bounded grid.** Use the multiples $w$ of $h^2$ from $N^2$ through $4N^2$. For any candidate path $P$ take $w\le v_0^P<w+h^2$. By (4) with upper start $w+h^2$ and $b_i=i$,
$$
 v_h^P\le w+h^2+h(h+1)/2+h^2/8.
$$
From $(q_0^A,v_0^A)=(10h,w)$ take the stationary first crossings at $k_i=v_{i-1}^A+q_{i-1}^A-a_i$ up through $h$. These scores are zero or one. The controls $b_i=q_{i-1}^A-a_i$ are at least $10h-A_i\ge8h$ and at most $11h$ on the load event. Apply (5), clipping controls outside this range if necessary off that event. We get $v_h^A\ge w+8h^2-h^2/8>v_h^P$. At the first strict crossing splice to $P$ as in Section 2. Hence for every $t\ge h$ through the last consecutively aligned row (prior to the first $r<B$, and at most $T$), the stationary optimum from this grid start has terminal flux at least $q_t^P$.

For every grid start and every length $t=bh$, $1\le b\le KD$, the optimum total score is at most $(\rho+\gamma)t$ outside a summable failure probability by (2) and the translation argument. All these grids have fixed finite size. Consequently, at aligned grid times
$$
 q_t^P\le10h+(\rho+\gamma)t-A_t\le11h-\gamma t.
$$
Rounding down to a grid time loses at most $(1+\gamma)h$ in this estimate. Using $q_t^P\le t$ before $h$ yields
$$
 q_t^P\le14h-\gamma t \tag{7}
$$
throughout the aligned prefix.

**No escape at a late low row.** At a first low row $t>N/8$ through $T$, (7) at $t-1$ gives $q_t^P\le14h-\gamma(t-1)+1$. But $q_t^P\ge-1-v_t^P\ge-1-h$ by the next row. These bounds are incompatible by the choice of $D$. Thus (7) holds throughout $1,\ldots,T$. Apply (4) one last time with $w=4N^2$ and $b_i=\lceil14h-\gamma i\rceil$ to get
$$
 0\le v_T^P\le4N^2+(14h+1)T-\gamma T(T+1)/2+h^2/8<0
$$
for large $N$, by the choices of $D,K$.

The comparison proves a summable bound for the real bad events because the finite prefix through $T+1$ required of any such path is already impossible on the good event. Couplings may be chosen separately at each scale since each bound transfers to the real marginal. Borel–Cantelli and the covering by $[N^2,4N^2]$ prove the ray obstruction.

## 6. Return to the origin

Use both ray bounds and the fact that in the origin stack the two directional counts both tend to infinity. Almost surely there is a finite $U$ depending only on the stacks and the loads off zero such that more than $U$ topplings at zero send more than the corresponding bound to **each** ray. If $\eta_0\ge2$, stability at zero requires $q_1^++q_1^-\le1-\eta_0$, so one ray obeys (6). Hence at most $U$ topplings at zero would be possible in a finite stabilizing array. For $\eta_0>2U+1$ this is impossible even without incoming particles. By the conditional support assumption this happens with positive probability given the off-origin loads and all stacks. Section 1 excludes fixation. For $\mu>1$, independently thin the particles with retention probability $1/\mu$. The thinned system has mean one, is stationary ergodic, and retains unbounded conditional support at zero since, even given all original off-origin loads and their thinning variables, every finite tail at zero has positive probability. An upper stabilizing array for the original loads would also work after thinning, which is impossible with positive probability. This completes the proof.

## Sources

* [S] Y. Shmalo, [Single-source density for the stochastic sandpile on the line](https://doi.org/10.5281/zenodo.25388427), Theorems 1 and 8, §§2–3, 5–6 and 9. We use the identification of the spatial score with the single-source limit, the ordered-row representation and its comparison tools.
* [C] C. Campailla, R. Kaiser, E. Sava-Huss and J. Überbacher, [Stochastic sandpile on $\mathbb Z$ mixes in linear time](https://arxiv.org/abs/2612.07571), §5.
* [F] C. Campailla, N. Forien and L. Taggi, [The critical density of the Stochastic Sandpile Model](https://arxiv.org/abs/2410.18905v2), §§2.1–2.2.
* For a related spatial approach in a different model see C. Hoffman, T. Johnson and M. Junge, [The density conjecture for activated random walk](https://arxiv.org/abs/2406.01731), §§7–8. The pair-row parity, loads and argument above concern the stochastic sandpile.
* [T] D. Titov, [Cutoff at the fixation density for the driven stochastic sandpile on a path](https://github.com/DTitovAI/physics-commons-research/blob/8e1b9a7b079f72ca91e88c85dc8a75027201a2d7/pc-90608-sandpile-cutoff/proof.md), [PC-90608 submission 5247](https://github.com/OpenRSI-Foundation/physics-commons/issues/5247).
* [K] fykuang02, [Exponential post-cutoff mixing and the macroscopic stationary sandpile](https://github.com/fykuang02/PC-90608/blob/v1/README.md), [PC-90608 submission 5466](https://github.com/OpenRSI-Foundation/physics-commons/issues/5466).
* [I] Y. Shmalo, [Total variation cutoff for the stochastic sandpile on an interval](https://doi.org/10.5281/zenodo.25389291).
