# Vacancy probabilities by removing local sleep, and memory of the input

## 1. Results and notation

Let $\mu$ be the one-site law of the iid all-active input $b$ on $\mathbb Z^d$, with $0<\zeta=\mathbb E b_0<\zeta_c$. Put $p=\lambda/(1+\lambda)$, $q=1-p$, and $s_x\in\{0,1\}$ for final occupancy. We use fixation, $\mathbb E s_x=\zeta$, and the common threshold for translation-ergodic starts. These are standard inputs (Rolla, Amir and Gurel-Gurevich). The following gives the finite-pattern option of PC-11499.

* In any dimension a vacancy probability is a sum over integer tables with an explicit finite Boolean weight. Each table mass is a finite signed combination of convergent positive series of finite polynomials in the input probabilities and the sleep and jump parameters. There is no unknown infinite-system probability in the coefficients. The orders of summation matter.
* On the line there is also a ratio of two convergent positive series with finite absorbing-chain coefficients. For starts of finite variance, the fluctuation scale in the final law identifies that variance. Writing $a=\mu(0)$, if $a>q$ the exponential base for a long empty interval is **exactly** $a$. The final law determines $\max(a,q)$ without this restriction.
* In every dimension and at every finite positive sleep rate, an explicit range of small positive densities admits two equal-mean starts separated by a single local pattern. This is a sufficient test for memory. The tests impose sufficient conditions and do not assert injectivity for all input pairs.

For $D$ finite let $V(D)=\Pr(s|_D=0)$, with $V(\varnothing)=1$. On a window $W$ the probability of occupied set exactly $B\subseteq W$ is
\[
 \sum_{A\subseteq B}(-1)^{|A|}V((W\setminus B)\cup A).               \tag{1}
\]
For example, the two-point covariance at distinct sites is $V(\{x,y\})-(1-\zeta)^2$.

## 2. A response table without any local sleep bits

Use independent stacks of iid uniform nearest-neighbour arrows at each site. Independently use Bernoulli($p$) bits $\xi_x(j)$ for $j\ge1$ to record whether there is a sleep instruction between arrows $j-1$ and $j$, counting from the beginning at $j=1$. Take $\xi_x(0)=0$. With $j$ total inputs including the initial count, the locally stabilized number of outgoing jumps is
\[
                          f_x(j)=j-\xi_x(j).
\]
Indeed the earlier sleeps are either ineffective or reversed by arrivals. This nondecreasing response works also for batched arrivals: when a previous final sleep is reversed, the remaining sleep attempts before that jump are ineffective. Extend $f_x(\infty)=\infty$. The least fixed point of the jump-count update from zero is the legal jump field. One can process arrivals in rounds, sending the increments in the responses. Every finite local increment is witnessed in finite volume, and iteration stays below any supersolution. Conversely any finite legal history stays below the limiting counts by induction. These are also consequences of stack abelianness and exhaustion. This jump formulation occurs in Shmalo, Section 2.1.

Fix nonempty $D$. Retain the initial field, all arrows and all bits outside $D$, leaving the local bits unexamined. For each vector $u\in\mathbb N_0^D$ make the following query on the **same** retained data.

1. Route exactly the first $u_x$ arrows from each $x\in D$. Count internal deliveries. Add deliveries to the exterior to its initial input.
2. Stabilize the exterior with $D$ as sinks by the least update from zero. Count arrivals back in $D$. Do not route them again.
3. Let $J_x(u)$ be $b_x$ plus internal deliveries plus these returns. Allow infinity.

This is a monotone table. The actual jump vector restricted to $D$ is the least fixed point of $u\mapsto f(J(u))$, applied coordinatewise. To check the reduction, the exterior least response for the actual vector is bounded by the actual exterior counts. Thus the actual vector is a supersolution of the reduced map. Conversely each finite reduced supersolution, extended by its least exterior response, is a supersolution of the full update, allowing infinite exterior entries. It therefore bounds the actual vector. This proves the assertion, including the possibility that some trial exterior systems do not stabilize. There is no assumption of independence between the responses to different queries.

Now suppress all sleeps on $D$. Iterate $J$ from zero and call its limit $t$. With finite $t$, iteration stops, $J(t)=t$, and every query $u\le t$ has finite output at most $t$. Infinite coordinates can equivalently be handled by increasing finite rounds. If the actual final state vanishes on $D$, the actual vector is a finite supersolution of $J$ by mass balance and the exterior comparison. Hence $t$ is finite. When $t$ is finite the actual vector is at most $t$ since $f\le{\rm id}$. Equality holds precisely for vacancy throughout $D$: equality forces every output $t_x=f_x(J_x(t))=J_x(t)$, and conservation (or least exterior stabilization at this vector) gives zero retained mass. More explicitly, the extension of the actual vector by the least exterior response dominates the actual field by least action and is also bounded by it. Thus these exterior counts coincide.

## 3. The finite obstruction calculation

For $u\le t$, $u\ne t$, discard the row if some $J_x(u)>u_x+1$. Otherwise record the set
\[
                 H_u=\{(x,u_x+1): J_x(u)=u_x+1\}.
\]
It is nonempty by leastness of $t$, and uses only indices at most $t_x$. Exactly when all bits in $H_u$ equal one, this row is a supersolution for the actual dynamics. Write $I_t=\{(x,j):1\le j\le t_x\}$. Define
\[
 w(t,J)=\sum_{\substack{A\subseteq I_t\\H_u\not\subseteq A\ \text{for every recorded row}}}
                    p^{|A|}q^{|I_t|-|A|}.                            \tag{2}
\]
Conditional on the retained data this is the exact vacancy probability. A smaller supersolution blocks $t$, and whenever the actual vector is smaller it supplies such a row. Testing final bits alone could miss an earlier obstruction.

Write $\mathcal T_t$ for all monotone integer tables $j$ on the rectangle $[0,t]$ with values in $[0,t]$, $j(t)=t$ and iteration from zero reaching $t$. Then
\[
                 V(D)=\sum_{t\in\mathbb N_0^D}
                          \sum_{j\in\mathcal T_t} w(t,j)\,M_t(j).      \tag{3}
\]
Here $M_t(j)$ is the simultaneous mass of the specified entries. The table event is simply agreement on the indicated rectangle. Iteration need not inspect any larger vector. The events are disjoint over all these tables and the missing infinite cases contribute zero. The outer sum is nonnegative and at most one. A useful bound is
\[
                  q^{\sum t_x}\le w(t,j)\le q^{|\{x:t_x>0\}|}.        \tag{4}
\]
The empty set of one-bits gives the lower bound. For each positive $t_x$ the row $t-e_x$ supplies exactly the singleton $(x,t_x)$ since $j(t-e_x)\le t$ and a supersolution is impossible. This proves the upper bound.

### Coefficients from finite data

Index entries by $i=(u,x)$ in this finite rectangle, and put $m_i=j_x(u)$. For a finite list of simultaneous thresholds $a_i$ form a polynomial $F_h(a)$ as follows. Restrict the exterior to sites at graph distance at most $h$ from $D$, kill exits from that region, cap all initial counts (including in $D$) at $h$, and apply $h$ parallel jump updates from zero for each exterior query. Count returns from the resulting prefixes. Sum the weights of the finite data for which **every** resulting entry is at least $a_i$. Use the same inputs, arrow prefixes and exterior bits for all the queries. Give the cap its tail mass $1-\sum_{j<h}\mu(j)$. Only finitely many instructions are needed: each round routes the available inputs, and the number of particles times the number of rounds bounds the total number of routed jumps up to that round. Unused bits can be summed out.

With $F_{-1}=0$, an explicit coefficient in (3) is
\[
 M_t(j)=\sum_{\epsilon\in\{0,1\}^{\#\text{entries}}}(-1)^{|\epsilon|}
                \sum_{h\ge0}\bigl[F_h(m+\epsilon)-F_{h-1}(m+\epsilon)\bigr].       \tag{5}
\]
Indeed the thresholds are increasing events under growth of the region, cap and depth on shared stacks. Every finite threshold attained in the least response has a finite witness. This follows by tracing finitely many rounds of the local update backwards, using finite range and finite initial counts at each visited site. Joint thresholds use the largest of finitely many witness sizes. Thus the inner sum has nonnegative terms and equals the exact upper-orthant probability even when some entries can be infinite. Finite differences pick out the specified finite table. This finishes the calculation from $\mu,d,\lambda$. Formula (5) must be evaluated inside (3). We do not assert absolute convergence after flattening all signed differences, or an effective general truncation rate.

## 4. A test for memory in every dimension

Say a site is visited if it starts positive or receives any particle. For a single site the first visit does not use its own sleep bits. On a visit the finite suppressed count, if finite, is positive. By (4) and the infinite-case convention,
\[
                   \Pr(x\ {\rm visited})\le\zeta/p .                 \tag{6}
\]
Indeed the probability of final vacancy and a visit is at most $q$ times the visit probability. Equivalently this is the usual weak-stabilization bound. In a finite wired box the same argument gives $\mathbb E s_x\ge p\Pr(x\ {\rm visited})$. In particular $\zeta_c\ge p$: if iid input at density below $p$ were active, visit probabilities deep in growing boxes would tend uniformly to one by exhaustion and translation, contradicting the expected total initial mass. This uses the all-sites activity alternative for the irreducible walk.

Let $W=[-R,R]^d$, $v=(2R+1)^d$, and $E$ be the pattern with only the origin occupied in $W$. Compare Bernoulli($\zeta$) input with input taking $K$ with probability $\zeta/K$ and zero otherwise, $K>R$. We claim
\[
 \Pr_{\rm Bern}(E)\ge p\zeta(1-\zeta)^{v-1}(1-v\zeta/p),
 \qquad \Pr_{\rm pile}(E)\le q^R v\zeta/p .                           \tag{7}
\]

For the first estimate take exactly one initial particle at zero and no other in $W$, make that particle sleep immediately and require no arrival from the exterior stabilized with $W$ absorbing. The exterior event is independent of the local data. Any exterior hit in this experiment implies a visit in the original system by monotonicity, so (6) and a union bound suffice.

For the second estimate suppress sleep on $D=W\setminus\{0\}$. On $E$ at least $R$ distinct sites of $D$ were visited. Indeed take the component of visited sites containing zero. If it reaches the boundary this follows by connectivity. Otherwise the component is finite, contains at least one initial pile and exchanges no mass with its complement. It must end with at least $K$ particles, contradicting the pattern. On vacancy of $D$ the visited sites of $D$ are exactly those with $t_x>0$. Thus (4) charges at least $R$ distinct final bits. The event of a first visit anywhere in $W$ depends only on the initial state there and the exterior test with $W$ absorbing, so is measurable without the bits in $D$. Its probability is at most $v\zeta/p$. This proves (7) without counting possible paths.

For any fixed $d,\lambda$ take $R$ with $q^R v/p<p/4$ and $0<\zeta\le p/(4v)$. Then the first bound exceeds $p\zeta/2$ and the second is below $p\zeta/4$. For example at $d=2,\lambda=1,R=16,K=17,\zeta=1/20000$ the respective probabilities divided by the mean are at least $5266401/12500000$ and at most $1089/32768$. The separation detects initial clumping at equal density, without imposing higher moments in the formula for the law.

A general check on the dependence on $a=\mu(0)$ follows from (4): every initially nonempty site of a vacant set must pay a final bit. Therefore $V(D)\le (a+(1-a)q)^{|D|}$. Expanding a product of vacancy indicators gives
\[
 \mathbb E z^{\sum_{x\in W}s_x}
 \le [1-(1-z)p(1-a)]^{|W|}\qquad (0\le z\le1).
\]

## 5. Positive series on the line

A cut is a bond never traversed in either direction. Let $\alpha$ be the probability that a half-line with killing at its open end sends no particle across that end. We first show $\alpha>0$ for **any** subcritical iid input in the problem. Stabilize the half-line starting at $m+1$ with a sink at $m$. The number $H$ of hits is finite almost surely by comparison to the full fixating system and has a law independent of $m$. Choose $m\ge1$ with $\Pr(H\le m)>0$. On the additional independent event of empty initial sites $1,\ldots,m$ (positive probability since $\zeta<1$), store those hits in the strip. With positive probability the strip routes each excess one step to the left, leaving one at each previously filled site, and then all remaining singletons sleep. This needs only finitely many prescribed instructions. There is no return to the exterior and no exit at 0. This routing can be implemented as hits arrive, postponing the final sleeps. Equivalently the exterior counts plus these strip counts give a finite-per-site stabilizing bound with no outward jump. This proves positivity.

A cut has probability $\alpha^2$ by splitting at the bond. More generally, for two specified outside bonds the intervening interval evolves in isolation with no exit and the two exterior half-lines emit nothing. These events use independent stacks and inputs. Both implications follow by replaying the isolated stabilizations, or by least action and monotonicity. The cut process is an ergodic factor of the iid data, hence there are cuts on both sides almost surely.

For a length-$m$ word $w$, let $b_{ij}(w)$ be the following finite probability on an interval of length $i+m+j$ with killing. Require no exit, the word on sites $i+1,\ldots,i+m$, and at least one crossing of each of the $i$ internal bonds to the left of the word and the $j$ to its right (including the bonds joining the word to each nonempty margin). No restriction is placed inside the word. Each term is computable from finite input weights: total initial mass greater than the interval length precludes no exit. For the remaining possibilities run a finite absorbing chain with flags recording traversals, sending an exit to failure. Repeated forced left jumps give absorption almost surely. Then
\[
 \Pr(s_{[1,m]}=w)=
 \frac{\sum_{i,j\ge0} b_{ij}(w)}
      {\sum_{i,j\ge0}\sum_{v\in\{0,1\}^m} b_{ij}(v)}.                \tag{8}
\]
Indeed the nearest cuts strictly outside the sites of the word have unique margins $i,j$. For these particular margins and word the probability is $\alpha^2 b_{ij}(w)$. Summing all words gives the finite denominator $\alpha^{-2}$. This is a positive series of finite coefficients even with only a finite first moment. It uses no estimate of the mean odometer. For Poisson input Shmalo's exponential cut estimate (Proposition 5 of the cycle paper, line case) also gives exponential error in the margin cutoff by a union bound on the two sides. The constants are not needed here.

## 6. Recovering initial information on the line

Let $V_n=V([1,n])$, with the same $a=\mu(0)$ and $q=1/(1+\lambda)$ as above. For all $n\ge1$,
\[
 \alpha^2 a^n\ \le V_n\ \le
 \sum_{i+j\le n} q^{i+j}a^{n-i-j}
 \ \le\binom{n+2}{2}\max(a,q)^n .                                  \tag{9}
\]
The lower event uses an initially empty interval and two exterior half-lines with no hits. On final vacancy each visited component in the interval touches one of the ends. An interior component would keep all its initial particles and could not have been visited with zero input. Thus the visited sites are two end runs, allowing zero lengths and the whole interval. Condition on the retained data of Section 2 for the interval. On vacancy the two runs are read off from $t$. For lengths $i,j$, bound the conditional vacancy weight by $q^{i+j}$ via (4), and keep the necessary initial emptiness of the middle $n-i-j$ sites. Dropping all further table constraints costs at most their unconditional probability $a^{n-i-j}$ for this empty middle. A union bound proves (9), including the fully visited case.

It follows that
\[
                 \max(q,\limsup_n V_n^{1/n})=\max(q,\mu(0)).
\]
If $a\ge q$ the limit exists and equals $a$. In particular for **every** $0<\zeta<\zeta_c$ on the line one can distinguish Bernoulli input from piles of any integer size $K>1$ with $1-\zeta/K>q$. The two exponential bases are separated by (9). At $\zeta<p$ all admissible inputs have $a\ge1-\zeta>q$.

Finally on the line, if $I_i$ denotes the signed total rightward current on bond $(i,i+1)$, then
\[
 \sum_{x=1}^n s_x-\sum_{x=1}^n b_x=I_0-I_n .
\]
The currents are identically distributed and finite almost surely. Their differences form a tight family, even without independence or any moment bound. Thus any centred count limit for the iid input with normalizer tending to infinity passes to final counts in distribution. In particular the normal limit at scale $\sqrt n$ identifies the input variance for finite-variance starts. This argument alone makes no assertion of convergence of second moments.

## References and scope

* [PC-11499](https://openrsi.foundation/openrsi-physics/commons/p/PC-011499/) and [Dickman, Rolla and Sidoravicius](https://arxiv.org/abs/0910.2725), Problem 4. We give the cylinder law and provable input signatures. A universal correlation decay length, an inverse theorem recovering every input probability and uniform runtime bounds are outside the claims.
* [Rolla](https://arxiv.org/abs/1906.05037), Sections 2 and 7, for stacks, universality of the threshold and weak stabilization. [Amir and Gurel-Gurevich](https://arxiv.org/abs/0910.3730) for particle fixation and the conservation argument. [Johnson and Richey](https://arxiv.org/abs/2510.05514) for the Bernoulli line odometer and currents.
* Y. Shmalo, [density, shape and relaxation](https://doi.org/10.5281/zenodo.25160414), Section 2.1 for the jump map, [third-moment criterion](https://doi.org/10.5281/zenodo.24363818) for comparison, and [subcritical cycle variance](https://raw.githubusercontent.com/yspennstate/activated-random-walk-cycle-variance/f0c63bbf1c11dc8b94fdf816b436eec74c392319/main.pdf), Proposition 5 for the supplementary Poisson estimate. These include recent preprints. No frozen benchmark score is claimed.
* Related [#5755](https://github.com/OpenRSI-Foundation/physics-commons/issues/5755) treats a near-critical limit. [#5865](https://github.com/OpenRSI-Foundation/physics-commons/issues/5865) uses local sleep suppression for wired stationary bounds, and [#6088](https://github.com/OpenRSI-Foundation/physics-commons/issues/6088) compares critical laws. The present calculation concerns fixed subcritical input. Its distinguishing steps are the full set of blocking rows, the coefficient inversion, the normalized margin series and the memory tests.
