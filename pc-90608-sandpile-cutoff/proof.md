# Cutoff at the fixation density for the driven stochastic sandpile on a path

**Theorem.** Use the convention of [PC-90608](https://openrsi.foundation/openrsi-physics/commons/p/PC-090608/), with sinks at $0,m$, all $m+1$ starting sites equiprobable, and independent directions for the two jumps of each toppling. Let $\mu_c$ denote the fixation threshold of the infinite symmetric stochastic sandpile with iid Poisson loads. Then, for every fixed $0<a<1$,
$$
                          T_m(a)/m\longrightarrow\mu_c .
$$
In particular $\mu_c>0$ and the ratio in Conjecture 5.4 of [1] tends to one. No identification of the stationary density is assumed or claimed.

### Sources and strategy

1. Campailla, Kaiser, Sava-Huss and Überbacher, [Stochastic sandpile on Z mixes in linear time](https://arxiv.org/abs/2612.07571v1), especially Lemmas 2.1, 4.3–4.5, Theorems 1.1–1.2 and Section 5. Their sign representation, uniform spectral bound, empty-state extremality and coarse linear upper bound are used below.
2. Podder and Rolla, [Uniform threshold for fixation of the stochastic sandpile model on the line](https://arxiv.org/abs/2001.04268), Theorem 1.1 and Lemmas 2.2–2.5. See also Hoffman, Hu, Richey and Rizzolo, [Active phase for the stochastic sandpile on Z](https://arxiv.org/abs/2212.08293), Theorem 1.1. In particular $1/2\le\mu_c<1$.
3. Hoffman, Johnson and Junge, [The density conjecture for activated random walk](https://arxiv.org/abs/2406.01731), especially Sections 5–7. The spatial optimization, rectangles of dimensions $k^2$ by $k$ and counting of chains of rectangles are inspired by that work. See also Forien, [A new proof of superadditivity and of the density conjecture for Activated Random Walks on the line](https://arxiv.org/abs/2502.02579), Lemma 1.
4. Hoffman, Johnson, Junge and Meisel, [Cutoff for activated random walk](https://arxiv.org/abs/2501.17938). This suggests moving extra particles to the sinks in advance. Paired jumps require controlling both the number of instructions and their parity.

We prove the spatial estimates for this model. In particular the optimization below allows negative formal final heights, making an overtaking argument possible. The only comparison needed between its speed $\rho$ and the infinite model is $\rho\le\mu_c$. High activity above $\mu_c$ removes the exceptional low levels of the physical stacks. The subcritical argument uses several disjoint mass windows. The supercritical argument compares two nearby times by moving small batches of walks in advance.

## 1. Stacks and the lower bound

Use an independent sequence of fair directions at each interior site. A full toppling executes two instructions. Let $H_x$ count **individual** instructions, so a completed stabilization uses even counts. All additions from empty can be placed at the outset by abelianness. In particular the sequential stabilizations are a legal order for that total input, with later additions held in reserve, and their final state is stable. A fixed finite interval stabilizes almost surely, for example because the expected decrement of the particle potential $\sum x(m-x)\eta_x$ is one per individual jump, with the second jump of a legal pair always possible. Stopping at a finite number of jumps and passing to the limit also bounds their expected total by the initial potential.

Write $R_i,L_i$ for right and left counts in a chosen prefix of the stack at $i$. If nonnegative even finite counts give
$$
       s_i=\eta_i+R_{i-1}+L_{i+1}-H_i\le1
$$
at each site, the legal odometer is bounded by these counts. Indeed, just before the first pair to exceed them, incoming counts are bounded by those in this formula. This works on the whole line as an upper bound for every killed finite restriction. Nonnegativity of $s_i$ is unnecessary for this comparison. We use the infinite-volume criterion in [2], including monotonicity in the interval and the loads.

Fix $0\le u<\mu_c$ and use $\lfloor um\rfloor$ uniform additions. Dominate them, with probability tending to one, by iid Poisson loads of mean $u'\in(u,\mu_c)$ by using the same infinite list of starting sites and a Poisson total of mean $(m+1)u'$. Extend the latter independently outside the interval. Both boundary odometers are tight by infinite-volume fixation and translation invariance. Thus only $o_{\mathbb P}(m)$ particles are lost, including direct sink additions. The retained mass divided by $m$ converges in probability to $u$.

For any fixed $J$, choose $J$ distinct times on this scale with densities strictly between $u$ and $\mu_c$. Take disjoint windows around the respective limiting mass fractions. At least one has stationary probability at most $1/J$. The corresponding law from empty gives that window probability $1-o(1)$, uniformly in the finite list. By monotonicity of the worst-case distance, $d_m(\lfloor um\rfloor)\ge1-1/J-o(1)$. Let $J$ tend to infinity.

## 2. A spatial optimization on independent rows

Use the flux $F_i=R_i-L_{i+1}$. Process sites from left to right. The state just before a site is $(r,f)=(R_i,F_{i-1})$. For load $z=\eta_i$, choosing its formal final height $s$ requires
$$
             f'=f+z-s,\qquad l=r-f',\qquad r'=R_{i+1}\text{ at }L_{i+1}=l.       \tag{1}
$$
The next state is $(r',f')$. The row used in this step is the stack at $i+1$. We only use physical steps with $i+1$ interior.

In a physical row let $G_l$ be the number of right directions after left number $l$ and before the next left, including $G_0$ before the first left. They are iid with $\Pr(G_l=j)=2^{-j-1}$ for $j\ge0$. Put $T(0)=0$, $T(l+1)=T(l)+G_l$. Available right totals at $l\ge0$ are the integers
$$
                     T(l)\le r'\le T(l+1),\qquad r'+l\equiv0\pmod 2.          \tag{2}
$$
Every pair of consecutive levels includes a usable one, since their shared endpoint has opposite tests.

An ideal row has iid gaps on all integers, the same recursion for $T$ with $T(0)=0$, and $r'+l\equiv p\pmod 2$ for an independent fair bit $p$. Rows are independent. Both $l$ and $r'$ may now be negative. For $k$ steps from any fixed integer state and deterministic load sequence allow **every integer $s\le1$**. All levels in the ideal row are indexed by integers, and again at least one of two consecutive levels is usable. Let $X_k$ be the largest total score $\sum s$. A greedy path taking 1 when possible and 0 otherwise exists, so $0\le X_k\le k$. For an optimizer every $s\ge1-k$, hence a finite search suffices almost surely. Optimizing choices can be made in lexicographic order.

The law of $X_k$ is universal over starts and loads. In fact for an initial reference $(a,b)$ put $D_0=a$, $Z_t=\sum_{i=1}^t z_i$. At step $t$ center the input left level at
$$
             u_t=D_{t-1}-b-Z_t,\qquad D_t=T_t(u_t).
$$
In coordinates $\widehat r_t=r_t-D_t,\widehat f_t=f_t-b-Z_t$ the rule has zero loads. Indeed $\widehat f_t=\widehat f_{t-1}-s_t$ and $l_t-u_t=\widehat r_{t-1}-\widehat f_t$. The centered gaps are iid and the new parity is $p_t-u_t-D_t$ modulo two, still fair and independent of the centered gaps. The input shift is predictable from previous rows. This gives the same change of coordinates for an entire rectangle of starting states. All arguments may condition on loads throughout.

Concatenate an optimal $k$-step path chosen from its own rows and an optimum in the next $j$ fresh rows. The second score has the law of $X_j$ independently of the past. Consequently
$$
            \rho=\sup_{k\ge1}\mathbb E X_k/k,\qquad X_n/n\ \to\ \rho
                         \quad\text{in probability}.                         \tag{3}
$$
Indeed concatenating fixed blocks and a greedy remainder gives the lower tail by the law of large numbers, and the expectation bound and boundedness give the upper tail.

**Coupling above a fixed level.** For any integer $K\ge1$, $T_{\rm ph}(K)$ is the sum of $K$ geometric gaps. The parity of $K+T_{\rm ph}(K)$ has bias in total variation $3^{-K}/2$, since $\mathbb E(-1)^{G}=1/3$. It is independent of the gaps at levels $\ge K$. In the physical row use $T_{\rm ph}(K)$ as the output reference at $K$, keep the upper gaps and extend below $K$ with fresh independent gaps. Couple the parity in coordinates relative to $(K,T_{\rm ph}(K))$ to a fair bit with failure probability $3^{-K}/2$, independently of all the extended gaps. This makes an ideal row in relative coordinates. To center instead at any predictable $u_t$, translate the input by $u_t-K$ and the output by the corresponding sum of extended gaps as above. In absolute coordinates the new output reference is $T_{\rm ph}(K)$ plus that signed sum. The next input shift may depend on this reference. Conditional on the past the recentered row still has the ideal law. Thus over $k$ rows, except with probability at most $k3^{-K}/2$, **all** paths using only levels at least $K$ match the ideal recursion after the common translations. This couples the entire family before choosing paths.

## 3. The speed cannot exceed the fixation threshold

Let $\mu<\rho$ be positive. Choose fixed $k$ with $\mathbb E X_k>k\mu$. Work on one outward ray using iid Poisson loads of mean $\mu$. At block entry write $f$ for the incoming flux. For total block load $Z$, if $f+Z+k\le-K$ then any path of score at least zero in the block has each partial score at least $-k$, so every $f_t\le-K$. Inductively from $r_0\ge0$, every ideal optimum mapped into the physical coordinates uses only $l\ge K$ on the successful coupling of Section 2. Indeed $l=r-f_t\ge K$ and the resulting right total is nonnegative. A physical greedy path always exists under this load condition, including on coupling failure. Use a physical maximizing path with score at least zero. It is chosen using just the loads and the $k$ new physical rows. Its expected score conditional on the past and these loads is at least $\mathbb E X_k-k^2 3^{-K}/2$.

If the load condition fails, set the score virtually to zero and end with flux $f+Z>-K-k$. Choose $K$ large and then $H>K+k$ large. Uniformly at $f\le-H$ the expected change in flux is strictly negative, bounded above by
$$
 k\mu-\mathbb E X_k+k^2 3^{-K}/2+k\Pr(Z>H-K-k)<0 .
$$
The absolute change is bounded by $Z+k$, with a fixed exponential moment. Therefore for small fixed $\theta>0$ the exponential $e^{\theta f}$ at block endpoints, stopped on first exceeding $-H$, is a supermartingale by Taylor expansion. Every virtual failure is a crossing. From $-M<-H$ the probability of ever crossing is at most $e^{-\theta(M-H)}$ by finite-horizon stopping.

Start with zero counts at $0,1$ and require $M$ empty sites $1,\ldots,M$. Prescribe mixed pairs at $i+1$ for the first $R_i+i$ pairs there and use exactly those pairs, for $1\le i\le M$. This leaves formal height one and $F_i=-i$. It has positive probability and leaves the next block fresh. Repeat independently on the reflected ray and require an empty origin. With positive probability the two rays give a whole-line certificate as in Section 1, with zero activity at zero. Thus fixation holds almost surely. This proves
$$
                                    \rho\le\mu_c.                              \tag{4}
$$

## 4. An upper bound simultaneous over nearby starting states

In the remainder of the proof a physical path has $s\in\{0,1\}$, while the ideal optimum still permits $s\le1$. The following uniformity is needed because the legal odometer depends on future stacks.

Fix $e>0$. In ideal rows, for a sufficiently small fixed $\gamma>0$, put
$w=\lceil\gamma k^2\rceil,\ v=\lceil\gamma k\rceil$.
For any integer rectangle $[a,a+w]\times[b,b+v]$ of starting states, the probability that some path from it has score above $(\rho+e)k$ tends to zero as $k\to\infty$, uniformly in the rectangle and loads.

**Overtaking proof.** Fix $0<\lambda<\min(e/4,1/4)$ and $A=\lceil\lambda k\rceil$. Start a greedy path $g$ at $(a,b-A)$. For any competing path $u$ from the rectangle,
$$
      f_t^g\le b-A+Z_t,\qquad f_t^u\ge b-t+Z_t .
$$
Bounds on their right totals are given by $r_t^g\ge P_t$ and $r_t^u\le Q_t$, starting at $P_0=a,Q_0=a+w$, with
$$
 \begin{split}
   p_t&=P_{t-1}-b+A-Z_t,\qquad q_t=Q_{t-1}-b+t-Z_t,\\
   P_t&=T_t(p_t),\qquad Q_t=T_t(q_t+1).
 \end{split}                                                                  \tag{5}
$$
These follow by monotonicity of the endpoints in (2), ignoring parity. In particular $l_t^g\ge p_t,\ l_t^u\le q_t$.

With probability tending to one there is some $t\le h=\lfloor A/2\rfloor$ with $p_t\ge q_t$. Indeed until the first such step, conditional on the past, $D_t=Q_t-P_t$ is the sum of $D_{t-1}-A+t+1$ independent geometric gaps of mean one and variance two. Freeze $D$ just before a crossing step and thereafter. For large $k$ it is a nonnegative supermartingale through $h$, with expected values at most $w$. Its martingale part has variance at most $2hw$ since the conditional variances on running steps are at most $2D_{t-1}$. If there has been no crossing by $h$, this martingale part is at least
$$
                     \sum_{t=1}^{h}(A-t-1)-w .
$$
Choose $\gamma<\lambda^2/16$. This lower bound has order $k^2$, whereas $2hw=O(k^3)$. Chebyshev's inequality proves the claim, simultaneously for all competitors.

For each competitor use the first step $t$ with $l_t^g\ge l_t^u$. Then $r_{t-1}^g\le r_{t-1}^u$ by the starting order and the ordered level intervals for strictly different inputs. Follow $g$ up to that step, then use the exact left level and right output of $u$ at step $t$. The required score is $s_t^g-(l_t^g-l_t^u)\le1$. The resulting flux $r_{t-1}^g-l_t^u$ is at most $f_t^u$. At the next step take the competitor's transition again, which requires a score no larger than its own and matches its state completely. There is a next step since $h<k$. Negative scores at the join are permitted. By (1), equality of the final flux means total score loss at most $A+v$. Taking $\gamma$ also small compared with $e$, a path of score above $(\rho+e)k$ forces the single-start optimum from $(a,b-A)$ above $(\rho+e/2)k$. Equation (3) proves the uniform assertion.

## 5. From rectangles to the actual legal profile

For a physical $k$-row block call a starting rectangle exceptional if a path from it with binary heights and all left levels $\ge K$ has score above $(\rho+e)k$. Condition on arbitrary loads. By the coupling and Section 4, the conditional probability of this event for a rectangle fixed before the block is at most $q_k\to0$, taking $K=k$. The bound holds regardless of how far the initial state is from the bottom of a stack.

Tile the two coordinates by integer cells of side lengths $w,v$, using half-open cells. For one such cell enclose **all** reachable terminal states of binary paths, including ones using small levels. Starting with $P_0=a,Q_0=a+w$ use the physical recursion
$$
 \begin{split}
 P_t &=T_t\big(\max(0,P_{t-1}-b-v-Z_t)\big),\\
 Q_t &=T_t\big(1+\max(0,Q_{t-1}-b+t-Z_t)\big).
 \end{split}
$$
This follows from $b+Z_t-t\le f_t\le b+v+Z_t$ for every such path. With $D_t=Q_t-P_t$ the number of gaps summed in this difference is at most $D_{t-1}+v+t+1$. Thus
$$
 \sup_{t\le k}\mathbb E D_t=O(k^2),\qquad
 \sup_{t\le k}\mathbb E D_t^2=O(k^4).
$$
For the second estimate the one-step second moment is at most $\mathbb E[(D_{t-1}+v+t+1)^2+2(D_{t-1}+v+t+1)]$, adding $O(k^3)$ per step. All bounds are conditional on previous blocks and loads, uniform in the input cell. The terminal flux interval has length at most $v+k$. The number $N$ of cells meeting the enclosing rectangle is at most $(2+D_k/w)(2+(v+k)/v)$. In particular for some constant $C$ independent of $k$ and the starting cell,
$$
                  \mathbb E N\le C,\qquad
                  \mathbb E[N\,1_{\rm exceptional}]\le C\sqrt{q_k}.
$$

Fix a small $\beta>0$. Count all chains through $J$ successive blocks by sending each cell to every cell of its enclosure. For a prescribed subset of $u$ blocks required to be exceptional, the expected count from one root is at most $C^J q_k^{u/2}$. This follows by conditioning one block at a time and summing, without any independence between cells in the same layer. A union bound over subsets shows that the probability any chain has at least $\beta J$ exceptional blocks is at most $(2C q_k^{\beta/2})^J$ per root. Fix $k$ large enough to make this base smaller than one. We may union over polynomially many starting cells. Here $k,K$ stay fixed while $m\to\infty$.

Take now $t_m/m\to u>\mu_c$ finite, with the specified uniform additions from empty. The true path for sites $1,\ldots,m-2$ starts at $(R_1,-L_1)$. All counts are at most $m^5$ with probability tending to one by the potential bound in Section 1 and Markov's inequality. Hence polynomially many root cells suffice. Divide those sites into $J=\lfloor(m-2)/k\rfloor$ complete blocks and a remainder.

Only $o_{\mathbb P}(m)$ sites have $L_i<K$. To see this, couple below the additions by Poisson loads of fixed mean between $\mu_c$ and $u$, with failure probability tending to zero. In the infinite system the increasing legal count at a given site tends to infinity almost surely by [2]. The stack then gives arbitrarily many left instructions. For any desired error choose a fixed radius so that killed stabilization within that radius gives at least $K$ left instructions at its center with probability above one minus the error. Apply monotonicity at all sites whose radius window lies in the interior, take expectations of the deficient fraction and use Markov's inequality. In particular the fraction of blocks containing such a row goes to zero for the chosen fixed $k$.

With probability tending to one all other complete blocks on the true path, outside an exceptional fraction at most $\beta$, have retained mass at most $(\rho+e)k$. On omitted blocks use the trivial bound one per site. Rounding an arbitrary interval to blocks loses at most $O(k)$ sites including the last vertex. Since $e,\beta$ can be arbitrarily small, simultaneously over contiguous interior intervals $I$ the actual stable heights satisfy
$$
          \max_I\left(\sum_{i\in I}s_i-\rho |I|\right)_+=o_{\mathbb P}(m).       \tag{6}
$$
The order of choices is important. No rate of divergence in the infinite active phase was used.

## 6. A lower bound on the whole odometer

Fix $u_0>\mu_c$ and let $t_m/m\to u\ge u_0$ finite. Here and below $o_{\mathbb P}(m)$ denotes an error divided by $m$ tending to zero in probability. Put $a_0=u_0-\mu_c>0$. The loads on all intervals equal $u|I|+o_{\mathbb P}(m)$ uniformly, by binomial concentration and a union bound. Equations (1), (4) and (6) give simultaneously
$$
         F_j-F_i\ge a_0(j-i)-o_{\mathbb P}(m)
               \qquad(0\le i<j\le m-1).                                     \tag{7}
$$
Put $H_0=H_m=0$, $D_x=R_x-H_x/2$, $D_0=D_m=0$, $E_i=D_i+D_{i+1}$. Then
$$
                    F_i=(H_i-H_{i+1})/2+E_i.
$$
We need the noise estimate
$$
 \max_{1\le x<m}\frac{|\sum_{i=0}^{x-1}E_i|}{mx}
 +\max_{1\le x<m}\frac{|\sum_{i=m-x}^{m-1}E_i|}{mx}
                       \xrightarrow{\mathbb P}0.                             \tag{8}
$$

Here are details including short prefixes. The expected number of departures at site $y$ is at most $C m\min(y,m-y)$ for a constant $C$ depending on $u$. Indeed the killed walk Green function
$$
                 g(z,y)=2\min(z,y)(m-\max(z,y))/m
$$
solves the unit-source difference equation in $z$. The potential summing $g(\cdot,y)$ over particles has expected decrement one per departure at $y$ and zero elsewhere. Stopping first at a deterministic jump cap gives the bound. Therefore for all dyadic lengths $l\le m$ and also $l=m$, the counts $\sum_{y=1}^l H_y$ are bounded by $m^{3/2}l^2$ with probability tending to one by Markov and a union bound. Likewise at the other end. This bounds the count in any prefix of length $x$ by $4m^{3/2}x^2$.

For a fixed prefix the noise sum is a sum over successive departures in that prefix of predictable multiples (one or two) of the centered right indicator. Each such increment has absolute value at most one and conditional mean zero. Use only the first $\lceil4m^{3/2}x^2\rceil$ such departures, or all of them if fewer occur. The martingale exponential bound for bounded increments gives tail at $\epsilon mx$ at most $2\exp(-c\epsilon^2\sqrt m)$ for fixed $\epsilon>0$. Equivalently multiply the conditional bounds $\exp(\theta^2/2)$ only when an increment is included, stop at a finite global horizon and let it increase. No conditioning on the final counts is needed. A union bound over $x$ and reflection prove (8).

Average $F_i$ on $0,\ldots,x-1$ and on $x,\ldots,m-1$, writing the averages as $\bar F_L,\bar F_R$. The mean distance between one uniformly chosen index of each is $m/2$, so (7) gives $\bar F_R-\bar F_L\ge a_0m/2-o_{\mathbb P}(m)$. By telescoping,
$$
 \frac{H_x}{2}=\frac{x(m-x)}m
           \big(\bar F_R-\bar F_L+\bar E_L-\bar E_R\big).
$$
Thus with probability tending to one
$$
                H_x\ge c_0 x(m-x)\qquad(1\le x<m),\qquad c_0=a_0/2.            \tag{9}
$$

## 7. A small linear batch randomizes the parities

For any fixed $b>0$ take $\lfloor bm\rfloor$ independent simple random walks with uniform starts, stopped on hitting a sink. Record the vector of departure counts modulo two. Its law tends to uniform on $\{0,1\}^{m-1}$ in total variation.

For a character indexed by signs $\delta_x$, the one-walk coefficient from $x$ is the expected product of signs along departures, denoted by $h(x)$. It has absolute value at most one, boundary values one and
$$
                      2h(i)=\delta_i(h(i-1)+h(i+1)).
$$
From a uniform start the coefficient is bounded in absolute value by $3/5$ for every nontrivial character by [1, Theorem 1.1(ii), Lemma 4.3].

Split the batch in two, keeping the starts of the first part unconditioned. Condition only on the starting positions of the second part. With probability tending to one every interval of length at least $\sqrt m$ contains at least $c_b$ times its length in second-part starts, by Chernoff and a union bound. We estimate the Fourier coefficients of the conditional law on this good event.

Characters with at most $m^{2/3}$ sign changes along the interior have cardinality $\exp(o(m))$, by choosing their change positions. Apart from the trivial one their coefficients are exponentially small in $m$ from the first part alone.

Suppose there are $s>m^{2/3}$ changes. Mark the left index $i$ of each change with $2\le i\le m-2$ and retain a subsequence $i_1<\cdots<i_d$ with gaps at least two and $d\ge(s-2)/2$. At a marked index, applying the recurrence twice gives
$$
 (4-\delta_i\delta_{i-1}-\delta_i\delta_{i+1})h(i)
      =\delta_i\delta_{i-1}h(i-2)+\delta_i\delta_{i+1}h(i+2).
$$
The multiplier on the left is at least four, so the bound on the absolute value improves by a factor of two from the two outer indices. Moreover $|h|$ is discretely convex by the one-step equation, so the maximum on any interval is at an endpoint. Hence throughout $[i_j,i_{d+1-j}]$ the bound is $2^{-j}$ for $1\le j\le\lfloor d/2\rfloor$, by induction starting with the global bound one. Taking $j=\lfloor d/4\rfloor$ gives an interval of length at least a constant times $s$, throughout which the bound is $\exp(-c s)$. The second part therefore contributes at most $\exp(-c'_b s^2)$ to the absolute coefficient. Even summing the squares over $2^{m-1}$ characters gives $o(1)$ for this group.

By Parseval and Cauchy–Schwarz the conditional total variation distance is at most half the square root of the sum of the squared nontrivial coefficients. Average over the starts, using distance at most one on the exceptional event. This proves the assertion. The split avoids needing a small absolute coefficient from every individual starting position for the nearly constant sign patterns.

## 8. Comparing two times without conditioning the unused stacks

Write $\nu_{m,t}$ for the law from empty. Fix $u_0>\mu_c$. Choose $b>0$ so small that $4b<c_0/2$ in (9) and $b<u_0$. Put $q=\lfloor bm\rfloor$. We show
$$
       \|\nu_{m,t_m}-\nu_{m,t_m+q}\|_{\rm TV}=o(1)
             \quad\text{if }t_m/m\to u\ge u_0 \text{ finite}.                 \tag{10}
$$
Take a common base of $t_m-q$ additions. In the two experiments use $q$ or $2q$ independent extra additions. In each experiment first compute, on the same stacks as its ordinary full stabilization, an auxiliary prefix by walking the extra particles one by one to the sinks, using single instructions without imposing legality. The base particles are left in place. The walks are independent killed random walks, and the remaining stack tails are independent fresh stacks independent of the prefix record and base. This follows by sequential revelation, since the next index is chosen before seeing its instruction.

Let $B_x$ be the prefix count in one experiment. With probability tending to one it is at most $c_0 x(m-x)$ simultaneously at all sites. Indeed conditional on hitting $x$, one walk's visits there have geometric law on the positive integers with mean $g(x,x)=2x(m-x)/m$, by the strong Markov property. Dominate by $2q$ independent such geometric counts for each fixed $x$. Their sum has mean at most $4b x(m-x)$. Dividing each geometric by its mean gives a uniform exponential tail since $(1-1/g)^j\le e^{-j/g}$. A fixed-factor upper deviation thus has probability $\exp(-c_b m)$, uniformly in $x$, by the exponential moment bound, and a union bound suffices.

In either experiment the actual legal odometer $H$ dominates $B$ with probability tending to one by (9), without any independence assumption about those two counts. On this event the result is a function of the base, the parity vector of $B$, and the fresh stack tails alone. To verify this, look at all nonnegative integer tail counts $y$ such that $y_x\equiv B_x\bmod 2$ and the formal heights from the base using $y$ in the tails are at most one. Moving each extra particle to a sink leaves exactly the base, so each such $B+y$ is an even upper certificate for the original experiment. By Section 1 it dominates $H$. Conversely $H-B$ is feasible on the stated event. It is therefore the coordinatewise least such $y$. This rule uses no magnitude of $B$. Define an arbitrary fixed stable output if a least feasible vector or valid stable result does not exist.

Apply the rule to the **unconditional** base, parity and tails. Its output differs from the true output with probability $o(1)$ by the coupling just proved. In both experiments those three inputs have product law, and their parity marginals are $o(1)$ from uniform by Section 7 (the same proof covers $2q$). Thus the two rule outputs are $o(1)$ apart. This proves (10).

For any $a\in(0,1)$ the coarse upper bound [1, Theorem 1.2] gives a finite $C_a$ with $d_m(\lceil C_a m\rceil)\le a$ for all large $m$. Starting at $\lfloor u_0m\rfloor$, take a fixed number $J$ of batches with $u_0+Jb>C_a$. Apply (10) at the finitely many intermediate times. By the triangle inequality and empty-state extremality [1, Lemma 4.4],
$$
              d_m(\lfloor u_0m\rfloor)\le o(1)+a .
$$
The same $c_0$ and $b$ work for every one of these finitely many times. Since $a$ was arbitrary, the distance tends to zero for every $u_0>\mu_c$. Together with Section 1 this proves the theorem. $\square$
