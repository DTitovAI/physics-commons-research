# Adjacent tags at diffusive separation in the ASEP speed process

**Denis Titov (DTitovAI) · PC-91692**

**Theorem.** The conditional laws in PC-91692 converge for every fixed $0<q<1$, $-1<u<1$ and $a>0$. Their common prescription below depends on $u,a$ only. It describes a joint law and does not presume independence or folded-normal marginals after conditioning. The regime $q=0$ is excluded.

Use $W_i=(1-U_i)/2$, $x=(1-u)/2$, $c=x(1-x)$, $b=a/2$. In the coordinate $\sqrt n(W_i-x)$ the first tag is in $I=(-b,0)$ and the second in $J=(-3b,-2b)$. All deterministic bin boundaries have probability zero.

## 1. An explicit formula

Here are instructions for computing the limiting joint Laplace transform. All limits in the instructions exist. The two discretizations concern speeds and time. In particular the formula uses no unknown conditional distribution of an ASEP configuration. Inside them there are just stationary Brownian queues.

Split each of $I,J$ into $l$ equal intervals. For each choice of a lower interval $(d_1,d_2)\subset J$ and an upper interval $(d_3,d_4)\subset I$, use independent two-sided Brownian motions $S_i$ with variance rate $c$ and drifts $d_i$, $1\le i\le4$, normalized at zero. Write $S_i(s,t)=S_i(t)-S_i(s)$. For cumulative inputs $P$ and service $S$ with strictly larger drift, set
$$
 Q(t)=\sup_{v\le t}\{P(v,t)-S(v,t)\},\qquad
 D(s,t)=P(s,t)+Q(s)-Q(t).
$$
Start with $P_{jj}=S_j$. In order of increasing $j$, for $k<j$ use $P_{k,j-1}$ and $S_j$ as the input and service, denote the queue by $Q_{kj}$, and set $P_{kj}=D$ (in increments). Define
$$
 M_4=S_4-P_{34},\qquad M_2=P_{24}-P_{14}.
$$
Both are nondecreasing in increments. For $\lambda,\nu\ge0$ put
$$
 f(s)=\exp\{-\lambda M_4(s,s+1)-\nu M_2(s,s+1)\}.
$$
For $k=1,2$ set $X_k=Q_{k3}$, $Y=Q_{34}$, $Z_k=Q_{k4}$, $H_k=Y-Z_k$. Split $[0,1]$ into $2^r$ cells. For a cell $[s,t]$ use the indicator
$$
 B_k(s,t)=\mathbf1\{\min_{[s,t]}X_k>0,\ H_k(s)>0,\ \min_{[s,t]}Y=0\}.
$$
The answer is
$$
 \boxed{\displaystyle
 \lim_{l\to\infty}\frac{c}{b^2}
 \sum_{\text{interval pairs}}\lim_{r\to\infty}
 \sum_{[s,t]}\mathbb E\,[f(s)(B_1(s,t)-B_2(s,t))].} \tag{1}
$$
One can take dyadic $l$. The signs come from subtracting two nested intermediate classes. The factor $q$ disappears only after normalization. As a check, setting both Laplace variables to zero must give one. This follows independently from (2) and the unweighted count argument in §5. The proof explains why sampling adjacent marks, a probability of order $1/n$, gives this formula.

## 2. Queue inputs and the unconditioned limit

Use the stationary speed theorem [A, Theorem 1.11, with the speed existence hypothesis supplied by G] and Martin [M, Theorems 1.5 and 3.2]. Reversal of the speed order is essential because in Martin's convention the larger label on the left exchanges at rate one. For $W$ the adjacent density at $w_0>w_1$ is
$$
 q+2(1-q)(w_0-w_1). \tag{2}
$$
In particular $n\Pr(E_n)\to qb^2$. Below we fix the four cuts $p_i=x+d_i/\sqrt n$ for all sufficiently large $n$. The four classes are the consecutive intervals up to those cuts, starting at zero. Values above $p_4$ are holes.

Use independent Bernoulli lines of densities $p_1,\ldots,p_4$. In the discrete version of the triangle in §1 the service on line $j$ processes the output of the preceding line, with classes in increasing priority order (class 1 served first). A fresh arrival accepts for sure when reached. Each waiting customer rejects independently with probability $q$. An unused service creates class $j$. For each prefix of classes $1,\ldots,k$, the cumulative queue $Q_{kj}$ thus has a Bernoulli input of density $p_k$ independent of its service line. At a service with a prefix arrival it serves this prefix. At a service without one, it fails to serve the prefix with probability $q^h$ at prefix height $h$. Heights refer to the start of a slot. One independent uniform at each line and slot suffices for the nested decisions, using the bottom interval of length $q^h$ for failure when possible. We use stationary causal queues (as in [M, §§3,5]). All future primitive slots are fresh.

For clarity, for rates $p<s$ the single queue has birth probability $\alpha=p(1-s)$, death probability $\beta(1-q^h)$ with $\beta=(1-p)s$, and invariant weights
$$
 \pi_h\ \propto\ \frac{z^h}{P_h},\qquad z=\alpha/\beta,\qquad
 P_h=\prod_{i=1}^h(1-q^i),\quad P_\infty>0. \tag{3}
$$
Its departure in a slot is Bernoulli $p$ independent of the next height. In fact the joint mass at next height $h$ and departure is $ps\pi_h+\beta(1-q^{h+1})\pi_{h+1}=p\pi_h$. Iterating gives i.i.d. departures in the past independent of the current height. This proves the prefix input assertion inductively and, in particular, independence of $X_k$ and $Z_k$ at a fixed time, since the latter uses only past departures from $X_k$ and fresh independent bottom-line randomness. The stationary single queues may be obtained from the remote past by monotone coupling, since a stationary finite upper queue visits zero and then coalesces with the queue started empty. This applies to each prefix with its own i.i.d. inputs.

Use the same letters for the discrete triangle, indicating scaling when necessary. After centering cumulative lines at $x$ per slot, dividing by $\sqrt n$ and taking $n$ slots per unit time, the whole triangle converges on compacts to §1, including the scaled queues (no centering of heights). Here and below we use linear interpolation. We detail this step to specify the joint initial law.

The primitive lines satisfy the two-sided functional central limit theorem. For each prefix, (3) gives tight diffusive initial heights, with limiting exponential rate $(d_j-d_k)/c$ by $P_h\to P_\infty$ and $\sqrt n(1-z)\to(d_j-d_k)/c$. The unused prefix-service count is a nondecreasing regulator added to input minus service. On a compact interval, except with probability $O(nq^L)$ it increases only at heights at most $L$, by a union bound. Its difference from the minimal nonnegative reflection regulator from the same initial state is between zero and $L+1$, by inspection at its last increase. Take $L=O(\log n)$ sufficiently large. Induction over the rows gives joint tightness and the reflection equations in any subsequential limit. A stationary solution on the whole line must equal the past-supremum version. On starting the reflection at $-T$, the extra term from that initial height tends to $-\infty$ in probability as $T\to\infty$ by tightness and the negative drift difference. Each prefix input has Brownian marginal by the i.i.d. property above. This identifies the joint limit as a functional of the primitive lines, without independence assumptions on the six initial heights. Positivity of increments and the order of the cumulative heights pass to the limit.

## 3. Counting the rare events before conditioning

Fix $k=1$ or $2$ and abbreviate $X=X_k,Z=Z_k,H=Y-Z$. Call the classes $k+1,\ldots,3$ intermediate. At the bottom queue $H$ is their waiting stock. Write $A$ for the unused services of $X$ (intermediate arrivals to the bottom), $U$ for those of $Y$ (class 4 output), and $V$ for those of $Z$ (all opportunities for intermediate or class 4 output). Then
$$
 dH=dA+dU-dV,\qquad d(V-U)=\text{intermediate departures}. \tag{4}
$$
These identities are for counts and also for their limiting Stieltjes measures. Write $N_k$ for the point count of adjacent pairs consisting of a class 4 at slot $i$ and an intermediate output at $i+1$. Thus $N_1-N_2$ counts the required bin pairs. Our use of $N_k$ over a window of $n$ starting slots will require **uniform integrability**, proved next.

### 3.1 Separation estimate

On any consecutive $m$ slots, $1\le m\le 2n$, the probability of both an $A$ and a $U$ is at most
$$
 C(m/n)^{5/4}. \tag{5}
$$
We include a proof. A small simultaneous value of $X,Y$ at a fixed time forces backward partial sums of three independent Bernoulli streams (input to $X$, line 3 and line 4) to be nearly ordered. Indeed both queues dominate the respective differences over every past interval. For $R\ge0$ this gives
$$
 \Pr(X\le R,Y\le R)\le C\left(\frac{R+1}{\sqrt n}\right)^{3\cdot 11/12}. \tag{6}
$$
To see the estimate, use the past $n$ slots and start the three walks, in that order, at $0,h,2h$ with $h=\lfloor R\rfloor+1$. The required event implies strict ordering throughout. First take common parameter $x$. The noncollision probability is the sum over strictly ordered endpoints of the determinant of the three binomial transition rows. This follows by canceling intersecting families by a tail swap at their first meeting. Unit Bernoulli steps cannot cross without meeting. Replace the shifted rows by the zeroth, first and second differences with step $h$ (triangular row operations). Summing absolute products bounds the determinant sum by six times the product of their $\ell^1$ norms. The first difference has norm at most $Ch/\sqrt n$ by unimodality and the binomial maximum bound. For the second, split the binomial into the convolution of its two half-length laws and difference once on each factor, obtaining $Ch^2/n$ (increase constants at $n=1$). For the true parameters all likelihood ratios on these $3n$ trials have bounded twelfth moment relative to common parameter $x$ since each one-step moment is $1+O(1/n)$ by Taylor expansion. Hölder gives (6).

Take $R=C_1\sqrt m(1+\log(2n/m))$. Each initial height is bounded by $R$ if its regulator increases in the block, except when a driving difference fluctuates down by at least $R/2$ or there is a failure at height above $R/2$. The former has probability at most $C(m/n)^2$ by the maximal bounded-increment inequality for the marginal i.i.d. differences, whose drift over the block is $O(m/\sqrt n)$. The latter costs at most $2m q^{R/2}\le C(m/n)^2$ for large enough fixed $C_1$. Combining with (6) and absorbing the logarithm proves (5). This estimate does not require independent queue heights.

### 3.2 Intervals with no intermediate arrivals

Start at any slot, and artificially treat all future line-3 services as priority arrivals to the bottom, suppressing intermediate input. Use the same primitive lines and uniforms. On an interval with no $A$ the bottom **projected** evolution agrees with this experiment through that interval. In the experiment the priority queue $Z$ is the ordinary queue of rates $p_3,p_4$. At each of its unused slots, with $d$ intermediate customers left, all of them reject with probability $q^d$, independently given the opportunity process and the current stock. This follows also by dividing a uniform on $[0,q^Z]$ by $q^Z$. A rejection gives class 4, a success reduces $d$ by one. Thus the total adjacent-pair count over the infinite experiment is bounded by
$$
 \sum_{d=1}^{H(0)}\mathbf1\{G_d\ge1\},\qquad
 \Pr(G_d\ge j)=q^{dj},\quad j=0,1,\ldots, \tag{7}
$$
where $G_d$ are independent numbers of failures before a success. Only the last failure at each stock level can contribute. The bound has uniformly bounded moments of every fixed order, conditionally on the starting state.

Divide the $n$ starting slots recursively into halves (rounded), always including one extra slot in checking the two types of regulator activity. Stop if there is no $U$ (no reward), if there is no $A$ (use (7)), or at length one (bound by one). A child is needed only if its parent had both types of activity. All potential child intervals and their starting times are deterministic, so the unconditional moment bounds for the artificial drains apply before imposing the parent event. By Hölder with exponent 10, its expected stopped reward is bounded by a constant times the parent probability to power $9/10$, even though the stopping test uses future information. Thus the total expected contribution at depth $j\ge1$ is bounded by $C2^{-j/8}$, by (5) and $5/4\cdot9/10=9/8$. The same bound summed over later depths applies to all unresolved blocks. A fixed number of levels has uniformly bounded second moments by (7). This proves uniform integrability and also shows that blocks with both kinds of activity at a fine fixed mesh can be discarded at a cost tending to zero in mean. For the latter assertion one can equally use (5), a union bound over mesh cells and uniform integrability.

## 4. The microscopic reward at depletion

Let $R_n$ denote the entire adjacent-pair count in the artificial experiment of §3.2 started at a deterministic cell boundary. We claim that for starting stocks tending to infinity its limiting mean is
$$
 w=cq, \tag{8}
$$
and the same factor applies against bounded macroscopic path tests as specified below. Proving only a mean would not suffice.

**Chain sampled at unused slots.** Consider the priority queue in that experiment. Its ordinary kernel $P$ at rates $p_3,p_4$ has the probabilities in (3). Mark the unused self-loops with diagonal matrix $M_{hh}=\beta q^h$. The height chain sampled at marks has kernel
$$
 K=\sum_{j\ge0}(P-M)^jM .
$$
Also allow the limit $p_3=p_4=x$. At equality the chain of ordinary heights is recurrent because its reversible weights $1/P_h$ are bounded above and below, so the sum of edge resistances diverges (or use the birth-death hitting formula). Each return to zero has a positive chance of a mark. Thus $K$ is stochastic including at equality. It is irreducible and aperiodic, and reversible with probability weights
$$
 \omega_h\ \propto\ (zq)^h/P_h.
$$
Indeed $P-M$ is reversible for the ordinary weights, even when these are not summable. For fixed states the mark kernel tends to its critical version in total variation per row, by truncating at a finite time and using almost sure occurrence of the critical mark. The probabilities $\omega$ converge in total variation by domination.

The first marked height is tight uniformly over the starting height and the approaching rates. Before hitting zero, the expected visits to a level $h\ge1$ are at most $C h$ from any start. At each visit a down step followed by hitting zero before returning has probability at least $C^{-1}/h$. Indeed the birth-death scale increments from 0 to $h$ are proportional to $z^{-j}P_j$ for $j=0,\ldots,h-1$, and the last is at least $P_\infty$ times the largest. The probability of a mark at height $\ge L$ before zero is thus at most $C\sum_{h\ge L}h q^h$. After zero, the first mark from zero is tight by finite-time convergence and recurrence. It follows that the law of the $j$th marked height approaches $\omega$ uniformly over starts when $n,j\to\infty$. In detail, restrict the first marked height to a finite set up to small error. For that set use convergence to equilibrium of the critical irreducible aperiodic positive recurrent mark chain in a fixed large number of steps, then finite-step convergence of the kernels and contraction of total variation for all further steps. At the limit
$$
 \mathbb E_\omega q^h=1-q,
$$
since $\sum_{h\ge1}(1-q^h)q^h/P_h=q\sum_{h\ge0}q^h/P_h$.

**Reward and decorrelation.** From initial stock $D$ the last failure at level $d$ contributes precisely if $G_d\ge1$ and the next opportunity is one calendar slot later. Its opportunity index, on $G_d\ge1$, is
$$
 J_d=D-d+\sum_{i=d}^D G_i .
$$
The failure counts are independent of the priority opportunity process. Given the marked height at index $j$, the probability of a mark in the very next slot is $\beta q^h$. Consequently the expected contribution for fixed $d$ tends to $q^d c(1-q)$ as $D,n\to\infty$, uniformly over the initial priority height. The tail over $d>L$ is bounded in expectation by $\sum_{d>L}q^d$. This proves (8).

Here is a precise weighted version. Write $\mathcal T_n$ for the scaled triangle of §2, including the primitive lines, and $\mathcal T$ for its limit. Take starting states from the stationary process at a deterministic time $s$ (rounded to a slot). On the region $H(s)>0$, the joint weak limit of $\mathcal T_n$ weighted by $R_n$ equals $w$ times the ordinary limit. More precisely, any subsequential joint limit with an additional real coordinate $R$ from $R_n$ satisfies
$$
 \mathbb E[R\mid\mathcal T]=w\quad\text{on }\{H(s)>0\}. \tag{9}
$$
The following localization justifies the assertion even for tests involving the future.

First test bounded Lipschitz functions of finitely many scaled primitive path segments, and multiply by a continuous cutoff supported where $D/\sqrt n>\varepsilon$ for fixed $\varepsilon>0$. The cutoff uses only the starting history. Truncate to levels $d\le L$ and to $\sum_{i=1}^D G_i\le L$. The omitted expected reward tends to zero uniformly as $L\to\infty$ by (7) and $\sum_{i\ge1}q^i/(1-q^i)<\infty$. For $D>2L+2$, all tested pairs of opportunities lie after opportunity $D-2L$ and through opportunity $D+L+1$.

Condition on the history through opportunity $D-2L$ of the artificial experiment. The height there is tight by the first-mark and kernel bounds, uniformly on the cutoff. The block through opportunity $D+L+1$ therefore has tight calendar duration for fixed $L$, by recurrence at the critical rates and finite-time convergence from bounded heights. Delete this block from the **future primitive sequences**, concatenating the fresh tail directly after the conditioning time. These are stopping times for the slots after $s$, with $D$ known at $s$. The modified primitive sequences have the same law given the history through the conditioning time as an ordinary continuation. Their scaled paths differ by $o_{\Pr}(1)$ on compacts since the summands are bounded and the block length tight. Use increments based at the cell start or, equivalently, re-anchor the paths at zero. The deleted block's reward can thus be averaged separately given the conditioning history, with vanishing error for fixed $L$.

For explicitness, on the truncation no level at least $2L+1$ is needed for a rewarded pair. Failures in the first $D-2L$ opportunities may affect the truncation or the indexing. Replace them by zero. The chance of any such failure is at most $\sum_{d>2L}q^d$ since the stock before those opportunities exceeds $2L$. The expected error tends to zero by (7) (the truncated count is at most $L$). Now the deleted segment starts with stock $2L$ and contains every tested contribution unless the truncation fails. Its conditional expected truncated reward differs uniformly from the infinite experiment mean for stock $2L$ by a quantity tending to zero with $L$. That mean approaches $w$ uniformly over the entering height by the uniform marked-chain convergence above, taking $n\to\infty$ then $L\to\infty$. Here independence is used for the concatenated future after the second stopping time. The cutoff and the segment up to the first stopping time are unchanged, and the replacement error for a bounded truncated reward is controlled by tight duration and uniform continuity on compacts. This proves the weighted identity for primitive tests with cutoff. Tightness and uniform integrability follow from (7). The limiting triangle is measurable in the two-sided primitives by §2. Bounded continuous primitive tests determine the conditional expectation, and letting $\varepsilon$ decrease proves (9).

## 5. Recognizing a transition in a fixed time cell

We record a boundary detail. At a deterministic time $s$, in a joint convergence coupling,
$$
  \Pr\{H(s)=0,\ H_n(s)>0\}\longrightarrow0, \tag{10}
$$
where in the probability $H_n$ denotes the unscaled stock. Thus microscopic leftover stock is negligible on this part of the limiting law. We give the proof since weak convergence of the scaled stock alone does not imply it.

Each of $X,Y,Z$ marginally is stationary reflected Brownian motion with strictly negative input drift and nonzero variance rate $2c$. At fixed endpoints they are strictly positive almost surely. On any fixed interval a hit of zero in its interior entails positive regulator increment almost surely, by the strong Markov property of that marginal motion and immediate oscillation from zero. These properties hold simultaneously on rational intervals. Both $X$ and $Y$ have past zeros and they have no simultaneous zero by (6) on a mesh and Brownian path regularity. In detail, (6) passes to open small-height events at fixed times in the limit. The paths are locally Hölder with any exponent below $1/2$ by reflection. With exponent $2/5$ and bounded Hölder constant, the union bound at mesh spacing $h$ is $O(h^{-1+(2/5)(33/12)})=o(1)$. Then remove the bound on the constant.

The regulator of $X$ charges no zeros of $Z$. Indeed $X(t),Z(t)$ are independent at each fixed time by §2. Approximate the regulator measure on a compact interval by a constant multiple of $\delta^{-1}\mathbf1_{\{X(t)<\delta\}}dt$ by the occupation density formula for reflected Brownian motion (with variance $2c$ the multiplier is $c$). The convergence of cumulative measures in probability follows from right local time at zero and the occupation formula, hence also weak convergence against continuous path weights along an almost surely convergent subsequence. For a continuous weight in $[0,1]$ supported at $Z<2e$ and equal to one at $Z=0$, independence and the bounded exponential densities give expected approximating integrals $O(e)$. Fatou and $e\downarrow0$ prove the assertion.

Compare the last zeros of $X$ and $Y$ before $s$. If the $X$ zero is later, some positive $A$ increment occurs since the last $Y$ zero while $Z>0$, on an open subinterval with $Y,Z>0$. Here $A$ is the limiting regulator of $X$. By (4) the stock becomes positive. It cannot return to zero while $Y>0$, because when $H$ is near zero and $Y$ is bounded away from zero, $Z=Y-H>0$ and $V$ cannot increase. Thus $H(s)>0$.

Otherwise one can find a rational time $v<s$ after the last $X$ zero with $\min_{[v,s]}X>0$ and a positive $U$ increment before $s$. On such a segment the discrete input $A$ has no mark with probability tending to one on this event. Indeed any mark at a height above $L$ costs at most $q^L$ per slot, and the scaled minimum is positive. There are order $\sqrt n$ unused total services by convergence of $U$. Until the stock empties these are failures in the artificial drain, whose total before emptying is tight by (7) and the bound on $\sum G_i$. Thus the stock is exactly zero by $s$ with probability tending to one on this event. Countably many choices of $v$ are allowed by first retaining a finite subcollection up to arbitrarily small probability. This proves (10). All convergence-coupling arguments here may use subsequences with uniform convergence on compacts. The probability bounds on bad discrete events hold in the original marginals.

Fix a mesh cell $[s,t]$, with half-open convention for starting slots. By §2 its discrete $A$ activity indicator tends to the indicator of an $X$ hit, and similarly $U$ activity tends to a $Y$ hit, by the same positive-minimum and positive-regulator arguments. Including one extra slot makes no difference. On a cell without $A$, the actual reward agrees with the artificial one up to the cell end. If $Y$ hits zero there, the large number of $U$ marks forces the artificial stock to empty before the end, so the entire artificial reward is seen, with probability tending to one on that event. Otherwise there is no reward with probability tending to one. By (10) zero limiting initial stock contributes nothing in mean on such cells. All these replacements pass to expectations by (7). Hence by (9), the limiting weighted contribution on cells with no $A$, testing at the left endpoint, is
$$
 cq\,\mathbb E[f(s) B_k(s,t)]. \tag{11}
$$
This argument uses the joint convergence and indicators identified above. It does not require continuity of a zero-hitting indicator on arbitrary paths.

Sum over the mesh. Cells with both types of activity can be discarded with error vanishing as the mesh shrinks by §3. Testing the counts for one unit of time starting two slots after each pair's first label rather than at the left endpoint also costs vanishing error because the scaled count processes are tight with continuous limits, so the oscillations vanish in probability in the successive limits, and the total rewards are uniformly integrable. By stationarity the expected sum over the $n$ starts equals $n$ times the expectation at zero. Subtracting the two projected counts in (11) now proves (1) for **bin counts** at fixed $l$ after division by $qb^2$ from (2). In particular the inner mesh limit exists because it approximates the same sequence of expectations with vanishing limsup error. The proof works for any bounded continuous test of the two scaled counts, including the constant one.

## 6. From bins to exact equality

We detail the last step because probabilities of exceptional events for a single typical tag need not be small under the conditioning here. Use a segment of $m=2n+2$ labels containing all pairs with starts $0,\ldots,n-1$ and their following observation windows. In this paragraph a bin is in the original $W$ coordinate. Its occupation (having at least one label in the segment) is given by at least one unused slot in a stationary two-line queue with rates $p,p+\Delta$ for the two bin ends. Call this probability $P_m(p,\Delta)$. For a start at height $j$ let $h_j$ be the probability of a mark by time $m$. Write $M$ for the positive part of the maximum of cumulative service minus cumulative arrival over the segment, including zero. Before the first mark the queue evolves by free differences. Hence
$$
 \Pr(M>j)\le h_j\le \Pr(M>j-L)+ m q^L\qquad (L\ge1). \tag{12}
$$
Indeed, unless the free walk comes within $L$ of empty, a first mark costs at most $q^L$ per slot. For $j>m$ one also has $h_j\le m q^{j-m}$.

For fixed $m$ the expected number of distinct $W$ values in any interval compactly inside $(0,1)$ is the integral over that interval of
$$
 g_m(p)=\partial_{\Delta+}P_m(p,0)
 =\frac1{p(1-p)}\sum_{j\ge0}\frac{P_\infty}{P_j}\,h_j(p,p). \tag{13}
$$
Indeed (3) gives $\pi_j/\Delta\to P_\infty/(p(1-p)P_j)$ because $(1-z)\sum z^j/P_j\to1/P_\infty$. The tail bound just given and continuity of each finite-slot probability give uniform convergence of the quotient on compact sets for fixed $m$. Sum occupancies on refining partitions and use bounded convergence, since at most $m$ values occur.

Let $M_d$ be the maximum on $[0,2]$ of Brownian motion of variance rate $2c$ with drift $d$, starting at zero. Uniformly for $p=x+O(n^{-1/2})$ with a fixed implied constant,
$$
 g_m(p)/\sqrt n\longrightarrow \mathbb E M_0/c,\qquad
 P_m(p,d/\sqrt n)\longrightarrow
 \mathbb E(1-\exp(-d M_d/c))\quad(d>0). \tag{14}
$$
For the first assertion sum (12) through $2m$, with $L$ a sufficiently large multiple of $\log n$, and use the geometric tail thereafter. Replacing $P_\infty/P_j$ by one costs $O(1)$ since the errors are summable. The sum is $\mathbb E M+O(\log n)$ at equal rates. Apply the functional central limit theorem and the maximal second moment bound. For the second assertion average (12) with independent initial height (3), whose scaled limit is exponential of rate $d/c$, and apply the same functional limit. These arguments hold on every sequence of such $p$, giving the stated uniformity.

Consequently, for one original tag window of length $b/\sqrt n$ the limiting expected excess of distinct values over occupied bins on the partition into $l$ bins is
$$
 b\mathbb E M_0/c-l\,\mathbb E(1-\exp\{-(b/l) M_{b/l}/c\})\ \longrightarrow\ 0
$$
as $l\to\infty$, by coupling the drifts on the same Brownian path. This bounds the chance of any collision of distinct values in a bin, and the same holds for the other window.

Finally, the number of adjacent pairs in the two **whole** tag windows is uniformly integrable by §3 with $l=1$. Outside the collision event every bin count for every tagged pair agrees exactly with the corresponding convoy count. On that event the error in the sum of bounded tests is at most twice their bound times the whole-window pair count. Its expectation vanishes in the successive limits by uniform integrability. Stationarity and (2) transfer this estimate to the conditional law at the two specified labels. Fixed-partition conditional laws are tight by count-process tightness and the same uniform integrability. The vanishing collision bound gives tightness for the exact counts as well. Every subsequential limit has (1) as its Laplace transform, which proves uniqueness and weak convergence.

**Scope.** This addresses the diffusive shrinking-window problem. It does not take $q$ to zero or one with $n$, or assert the fixed, exactly prescribed two-speed disintegration asked for in [S, final question 5]. For instance at $q=0$ the leading term of (2) at this scale vanishes.

## References and inputs

* [A] G. Amir, O. Angel and B. Valkó, [The TASEP speed process](https://arxiv.org/abs/0811.3706), Theorem 1.11 for the ASEP extension, with time and speed normalized as here.
* [G] A. Aggarwal, I. Corwin and P. Ghosal, [The ASEP speed process](https://arxiv.org/abs/2204.05395), Theorem 1.1 and §1.
* [M] J. B. Martin, [Stationary distributions of the multi-type ASEP](https://arxiv.org/abs/1810.10650v3), Theorems 1.5 and 3.2, §§3, 5 and 6. We use the priority queues, stationary identification and adjacent law.
* Y. Tian, [On the convoy of the ASEP speed process](https://arxiv.org/abs/2512.19897v1), §§1–2, and [S] Y. Shmalo, [Limit laws for the convoy in the ASEP speed process](https://doi.org/10.5281/zenodo.25646691), §§1–2 and open questions. These treat the one-tag queue and its asymptotics.
* O. Busani, T. Seppäläinen and E. Sorensen, [Scaling limit of the TASEP speed process](https://arxiv.org/abs/2211.04651), for the related stationary horizon and speed-value process at total asymmetry. Here the two-tag conditioning and the positive $q$ microscopic reward require separate arguments.
