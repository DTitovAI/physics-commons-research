# A linear budget for subcritical activated random walk on the discrete torus

## 1. Statement

Fix $d\ge1$, $0<\lambda<\infty$, and write $\rho$ for the infinite-lattice Poisson critical density. On the nearest-neighbor torus of side $L$ and volume $N=L^d$, start empty and add independent uniform particles, stabilizing after each addition. Use $U_k$ for the number of jumps from the $(k+1)$st addition through stabilization.

**Theorem.** For every fixed $0<t<\rho$ there are positive constants $c,C$ (allowed to depend on the fixed parameters) such that, for all sufficiently large $L$,
\[
 \Pr\left\{\sum_{k=0}^{\lfloor tN\rfloor} U_k>CN\right\}
 \le C\exp(-c L^{1/16}).                                      \tag{1}
\]
In particular the answer to PC-12565 is yes. This controls all insertions through the stated one simultaneously. It does not give a bound on the expectation on the exceptional event or a prediction of typical avalanche size.

The linear budget on a cycle is already in Shmalo's Corollary 1.2. The argument here treats all dimensions by a local estimate on a stopped history. A high departure count near a local maximum forces an almost critical amount of mass around it. Two different finite-time averages of a killed walk will be needed to see this. We prove a joint estimate so that summing the local costs loses no logarithmic factor.

## 2. Stack facts and a lower tail

At each site take independent instructions with sleep probability $p=\lambda/(1+\lambda)$ and otherwise a uniform neighbor jump. All stacks are independent. A sleep with company does nothing. Arrival wakes a sleeper. This is the jump and sleep law of the continuous-time process, allowing null sleep attempts. Use the abelian and least-action properties in Rolla, Section 2. A legal step uses an active particle. An acceptable step may first wake a sleeper. Any legal prefix uses no more instructions at any site than an acceptable stabilization on the same stacks, hence no more jumps along any outgoing edge. This follows by considering the first excess instruction, moving arrivals before the common local prefix and using monotonicity in the number of arrivals. Adding active input preserves legality of earlier moves. In particular successive additions can be advanced to time zero, preserving total jump counts through the last stabilization. On the torus with at most $N$ particles stabilization is almost sure. From every state, excess particles can be moved along paths to holes and all lone active particles put to sleep with positive probability. Finiteness and order independence suffice.

In a finite box kill exits. Denote the retained count from one active particle per site by $S_B$. Extras above this start can first be routed to exit with company, leaving this same start and fresh instructions. For any deterministic active start the retained count is stochastically at most $S_B$. Indeed adding to an all-active start increases the count in stochastic order. Force the extras to exit by acceptable moves through sleep attempts, then stabilize the original actives on fresh stacks. The acceptable procedure has at least the legal exits. Now augment to at least one per site. These arguments concern total counts.

Here is the partition comparison from PC-10344, included to specify the input precisely. In a finite killed network with all starts active, diverting an edge to the sink decreases the total in stochastic order. Write $P_0,P_1$ for the original and diverted jump kernels including the sink. At the changed site $a$, use the original instructions before index $j$, force instruction $j$ to be a jump to $y$, and use the diverted law thereafter. Let $F(y)$ be the probability of reaching a fixed final count threshold, including histories missing the mark. For any vertex $z$, postpone toppling $z$ whenever another site is active, until stabilization or the marked jump, tentatively sent to the sink. If the jump is reached, $z$ is then empty or active. A successful earlier sleep there would have ended the process. All unused instructions have the diverted law. Restoring delivery to $z$, one may acceptably force the extra particle through its first jump before stabilizing. This restores the previous background before delivery of that jump. By least action,
\[
                   F(z)\ge (P_1 F)(z).
\]
For this row the same prehistory is used for every destination. The vector $F$ itself is independent of the chosen legal order. The absorbing chain gives $F(z)\ge F(\partial)$. Thus restoring original instruction $j$ in place of the diverted one, with indices below $j$ already restored, increases the tail. The finite prefix interpolation tends to the original law since stabilization reads finitely many instructions almost surely. Indeed ordinary killed stacks permit routing all particles to the sink with uniformly positive probability in bounded time for fixed total mass. Finitely many special instructions at one site can be used or left unread by first clearing all other sites until needed. Cutting all cross edges now gives domination over a sum of **independent** killed counts on any partition.

Consequently, for a cube of side $\ell$ and any fixed $\epsilon>0$,
\[
        \Pr(S_B<(\rho-\epsilon)|B|)\le C e^{-c |B|}.             \tag{2}
\]
For Poisson intensity $q<\rho$ the mean number of exits is $o(|B|)$ by Rolla and Tournier, Proposition 10. Domination therefore gives $\liminf \mathbb E S_B/|B|\ge\rho$. Tile a large cube by cubes of a sufficiently large **fixed** side with mean density above $\rho-\epsilon/3$, discard the small remainder and apply the bounded independent sum inequality. Only the lower estimate is used.

## 3. A cell test valid even before completion

Consider a legal history from a fixed batch, stopped at a prefix. Write $b,z,u$ for initial counts, current total counts (sleeping or active), and numbers of departures. For a cell $D$, advance the realized arrivals from outside to its start, and kill exits. The internal steps of the prefix are still legal. After those steps the internal state is unchanged by advancing these arrivals. This follows by commuting additions past the local instructions, including ineffective sleeps. Complete the cell in isolation. Its final mass cannot exceed $z(D)$ and its jump counts dominate the recorded prefix there. For a complete history the replay already ends stable.

Fix a small $\epsilon>0$. Let $H$ be large, $R=\lfloor a\sqrt H\rfloor$ for a fixed $a>0$, and $\ell=\lfloor\sqrt R\rfloor$. On a side-$\ell$ cube $D$ the following implication holds except for a cell-stack event of probability at most $C e^{-c\ell^d}$, uniformly in the initial active input, provided at most $2H$ departures per site occurred just outside it:
\[
 \#\{y\in D:u_y\ge H/2\}\ge(1-\epsilon)|D|
 \quad\Longrightarrow\quad z(D)\ge(\rho-3\epsilon)|D|.         \tag{3}
\]
Here and below the cap is a premise, never a conditioning event.

For each fixed vector of imports, first route only excess above one per site in the killed replay. The remaining sites each carry zero or one active. If there are at most $2\epsilon|D|$ holes, fill them after stabilization by active additions and stabilize again. The resulting mass has the law of $S_D$ conditional on the routing transcript by batching on the fresh suffix. Filling increases the mass by at most the number added. Thus (2) bounds the failure probability in this case.

If there are more holes, none of them sent a first-phase jump. Under the premise of (3) the second phase alone must use at least $\epsilon |D|H/2$ jumps. Given the first phase, label at most $|D|$ remaining particles and give them independent random walk paths to exit. These bound the total number of jumps, even with repeated waking. This fresh-path construction is for the law of the completed replay. For the exit time $\sigma$ from $D$, $\sup_y\mathbb E_y \sigma\le C_d\ell^2$ by projection, so Markov's inequality in successive intervals gives $\sup_y\mathbb E_y e^{c_d\sigma/\ell^2}\le C_d$. Since $H/\ell^2\to\infty$, the required probability is at most $e^{-c|D|}$. The full odometer of the replay is order independent even though the order representing the prefix may differ from the two phases.

There are at most $(1+4dH)^{C_d\ell^{d-1}}$ possible import vectors. A union bound preserves the exponential estimate. This is the high-activity cell argument of Shmalo and PC-12562, applied here to prefixes. For independent initial counts, tests on disjoint cells use independent counts and stacks. No independence of the actual imports is assumed.

## 4. A stopped near-maximum costs stretched-exponential probability

Take independent Poisson input of mean $q$ with $t<q<\rho$. A single nonanticipating legal order is used. We observe it at a common stopping time, eventually chosen as stabilization or the first global cap, whichever comes first. Set $A=I-P$ with $P$ the torus jump kernel. For a test $f$ and a jump $y\to w$ write its centered increment as $f(w)-Pf(y)$. Their sum $M_f$ satisfies
\[
         \langle f,z-b\rangle=-\langle Af,u\rangle+M_f.          \tag{4}
\]
One can reveal whether there is a jump before exposing its direction.

Put $r_0=1+\delta$, with $0<\delta<1$. A site $x$ qualifies at height $H$ if
\[
 u_x\ge H,\qquad u_y\le r_0H\quad
       (y\in B^+=x+[-R-1,R+1]^d),\qquad R=\lfloor a\sqrt H\rfloor.    \tag{5}
\]
Use heights for which $2R+4<L$. We prove that for any specified $k$ centers with disjoint $B^+$ at the same height, the probability they all qualify is at most
\[
                     (C e^{-c\sqrt R})^k .                     \tag{6}
\]
Constants will be fixed in order below.

### Two tests with compatible boundary signs

Use $B=x+[-R,R]^d$, $n=R^2$, and the lazy killed kernel $K=(I+P_{BB})/2$. With zero extension set
\[
 g=\sum_{j=0}^{n-1} K^j\delta_x,\quad
 h=\sum_{j=0}^{n-1}(n-1-j)K^j\delta_x,\quad T=\sum g .
\]
Here $\delta_x$ is a point mass. We have $n/2\le T\le n$. Indeed, the lazy walk stopped at exit or $n$ has mean squared displacement at most $n/2$, and exit requires displacement at least $R+1$. In $B$,
\[
 Ag=2(\delta_x-K^n\delta_x),\qquad Ah=2(n\delta_x-g).
\]
Outside $B$ each left side is nonpositive and supported on the rim. Their full sums are zero. Thus under (5)
\[
 \langle Ag,u\rangle\ge-2\delta H,\qquad
 \langle Ah,u\rangle\ge 2\left(\sum g(y)(r_0H-u_y)-n\delta H\right). \tag{7}
\]
In the second formula the additional exterior deficit is nonnegative. Using the square of the infinite-time Green kernel in place of $h$ would not give this sign.

### Sizes and error probabilities

We record details to make the dimension dependence of the estimates explicit. For $j<n$ the entries of $K^j$ are at most $C_d(1+j)^{-d/2}$. In the cube, the orthonormal basis is a product of normalized sines at frequencies $\pi l_i/(2R+2)$ with $1\le l_i\le2R+1$. The absolute values are at most $C_d R^{-d/2}$, first differences at most $C_d|l| R^{-1-d/2}$, and the eigenvalues $(1+d^{-1}\sum_i\cos(\pi l_i/(2R+2)))/2$ lie between zero and $\exp(-c_d|l|^2/R^2)$. Summing the Gaussian bound gives the entry estimate. In particular
\[
 \|g\|_\infty\le C R,\quad 0\le h\le n g,\quad
 \langle g,Ag\rangle\le 2g(x),\quad \langle h,Ah\rangle\le 2n h(x).
\]
For fixed $0<\beta<1$, discard the terms $j<\lceil\beta n\rceil$ from $g$ to obtain $w$. The same sine sums give
\[
 \sum(g-w)\le\beta n+1,\quad
 \|w\|_\infty\le C_\beta n R^{-d},\qquad
 \max_{y\sim z}|w(y)-w(z)|\le C_\beta n R^{-d-1}.              \tag{8}
\]
This step avoids requiring the full Green test to be flat at its source.

For any fixed $\epsilon>0$, except with probability $Ce^{-cR}$,
\[
             \langle g,b\rangle\le(q+\epsilon)T,\qquad
             |M_g|\le\epsilon n,\qquad |M_h|\le\epsilon n^2       \tag{9}
\]
where the martingales are truncated locally after the first $\lfloor r_0H\rfloor$ jumps **per departure site**. These coincide with the required sums under (5). The Poisson upper tail follows by using a parameter $c_\epsilon/\|g\|_\infty$ in the exponential moment, since $\sum g^2\le T\|g\|_\infty$. For the martingales, sum the squared ranges of the neighbor values over sites. This costs at most $C_d\langle f,Af\rangle$ by the edge energy formula. The predictable squared range budget for $g$ is at most $C_d H R$ and for $h$ at most $C_d H n^2 R$. Conditional Hoeffding gives (9), since $H\asymp_a R^2$. Stopping is justified by first imposing any deterministic time horizon and then passing to the limit.

Because $z\ge0$ and $h\le ng$, (4), (7) and (9) imply
\[
 \frac{\langle g,z\rangle}{T}\le q+3\epsilon+4\delta H/n,\qquad
 \frac{\sum g(y)(r_0H-u_y)}{HT}
       \le 2\delta+(q+2\epsilon)n/H .                          \tag{10}
\]
For the second inequality use $\langle Ah,u\rangle\le\langle h,b\rangle+|M_h|$.

### Incompatibility and joint cost

Choose $\epsilon>0$ sufficiently small compared with $\rho-q$, for instance $(\rho-q)/100$. Tile $B$ by full side-$\ell$ cells plus a leftover strip of at most $C_d\ell R^{d-1}$ sites. On every full cell replace $w$ by its minimum and set it to zero on the strip. This gives $w_*\le g$ with mass at least $T-\beta n-1-C_\beta n\ell/R$. If a cell fails the premise of (3), over an $\epsilon$ fraction of its sites have a deficit $r_0H-u_y\ge H/2$. The **total** $w_*$-mass of such cells is at most
\[
          (2/\epsilon)T\,[2\delta+(q+2\epsilon)n/H].
\]
First take $\beta$ small enough to lose at most $\epsilon T$ in the approximation for large $R$. Then take $a$ small and finally $\delta$ small so the last display is at most $\epsilon T$ and $4\delta H/n\le\epsilon$. This is possible since $n/H\to a^2$. Whenever (3) holds on all cells,
\[
           \langle g,z\rangle\ge(\rho-3\epsilon)(1-2\epsilon)T
                             >(q+4\epsilon)T ,
\]
contradicting (10). This applies also to a prefix with active particles present.

Thus each center in (5) needs either a local count or cell failure, or a signed martingale failure. The former union costs $C e^{-c\sqrt R}$ per center independently on disjoint boxes, by (3), the Poisson estimate and a polynomial cell count. For any specified $j$ martingale failures choose their signs and test types. Sum their signed truncated martingales, dividing the $h$ ones by $n$. A jump contributes at most one term because the enlarged boxes are disjoint. The squared range budget is at most $C j H R$ and the required sum is at least $j\epsilon n$, costing $e^{-cjR}$. For a mixture of local and martingale failures bound the intersection by the geometric mean of the two probability bounds. Summing over at most $5^k$ assignments proves (6), with changed constants. No conditioning on selected maxima or their jump counts was used.

## 5. Counting peaks and returning to one insertion

Use geometric levels $H_i=H_0r_0^i$, $R_i=\lfloor a\sqrt{H_i}\rfloor$. Start at a large constant $H_0$, and let $J$ be the largest index with $R_J\le L/10$. Stop at stabilization or the first time a site reaches $\lceil H_J\rceil$ jumps. Even with too much Poisson input, this stopping time is finite almost surely since an infinite legal run must make infinitely many jumps. On reaching the cap, the first site there qualifies at level $J$, as $\lceil H_J\rceil\le r_0 H_J$. By (6) this costs at most $CN e^{-c\sqrt{R_J}}$, with $R_J\asymp L$.

Let $B_i$ be the count of qualifying centers for the stopped history. With probability at least $1-C\exp(-c L^{1/16})$ the cap is not reached and
\[
                         B_i\le N R_i^{-d-4}\quad (0\le i\le J). \tag{11}
\]
For $R_i>L^{1/8}$ use (6) at single centers and a union bound, excluding even one. For smaller radii, violation would give at least $k=\lceil c_d N R_i^{-2d-4}\rceil$ centers with disjoint enlarged cubes, by greedy deletion of at most $C_d R_i^d$ candidates per choice. Here $k\ge c_d L^{d-(2d+4)/8}\ge c_d L^{1/4}$. The cost is bounded by
\[
                   (eN/k)^k(C e^{-c\sqrt{R_i}})^k
                   \le e^{-c' k\sqrt{R_i}}
\]
since $N/k\le C_d R_i^{2d+4}$, choosing $H_0$ large enough. There are $O(\log L)$ levels.

For a vertex with $u_y\ge H_0$ take the highest level it reaches. If it fails (5), move to a vertex in its enlarged cube with count above the next level. Repeat. On the no-cap event this ends at a qualifying center of some level $i$, within torus distance $C R_i$ in the maximum norm by the geometric sum. The original vertex has count at most $r_0H_i$ and at most $C R_i^d$ vertices can be assigned to that center. Hence (11) gives
\[
         \sum_y u_y\le NH_0+C\sum_i B_i R_i^{d+2}
                \le N\left(H_0+C\sum_i R_i^{-2}\right)\le C'N.
\]

Finally sample a Poisson number of mean $qN$ of independent uniform points. Except with probability $e^{-cN}$ the list contains the first $\lfloor tN\rfloor+1$ points. Under the common stacks a stabilizing batch for the longer list bounds the jump counts of the shorter one. Use batching from Section 2. This proves (1) and handles the offset of the specified insertion.

## References and scope

- [Physics Commons PC-12565](https://openrsi.foundation/openrsi-physics/commons/p/PC-012565/) and [L. Levine and V. Silvestri, Section 6, Question 22](https://arxiv.org/abs/2306.01698). Only the subcritical side in the specified probability sense is addressed here.
- [L. T. Rolla, Section 2](https://arxiv.org/abs/1906.05037) and [L. T. Rolla and L. Tournier, Proposition 10](https://arxiv.org/abs/1507.04732) for stacks, criticality and the subcritical exit bound.
- [N. Forien, Sections 2–3](https://arxiv.org/abs/2502.02579) and [PC-10344, issue 7470](https://github.com/OpenRSI-Foundation/physics-commons/issues/7470) for the diversion method. Section 2 gives the needed proof.
- [C. Hoffman, T. Johnson and M. Junge, Proposition 8.12](https://arxiv.org/abs/2406.01731), [T. Johnson and J. Richey](https://arxiv.org/abs/2510.05514), and [Y. Shmalo, Theorem 1.1 and Corollary 1.2](https://doi.org/10.5281/zenodo.24460413) for preceding one-dimensional results. Shmalo's fixed-count cycle result gives the linear conclusion there with error bounded by a constant times $(\log L)/L$. His [cycle variance work](https://doi.org/10.5281/zenodo.25402555) also studies untouched edges. We claim no priority for the linear order on the cycle.
- [Y. Shmalo, Density, aggregate shape and relaxation, Section 3](https://doi.org/10.5281/zenodo.25160414) and [PC-12562, issue 5253](https://github.com/OpenRSI-Foundation/physics-commons/issues/5253) for the high-activity cell method. Here it is paired with a two-test estimate at local maxima and a joint count over scales on a closed torus.
