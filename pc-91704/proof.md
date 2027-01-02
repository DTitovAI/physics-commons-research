# A fixed three-site core for recurrent reinforcement on the line

Denis Titov · PC-91704 · proposed proof

## 1. Statement and strategy

Use the initial state and local times of [Xiaotian Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17962). The walk starts at 0, $L_i(n)=1+\sum_{m=0}^n 1_{\{X_m=i\}}$, and on leaving $i$ chooses one of its two neighbours with probabilities proportional to their weights. Assume only positivity, monotonicity (nondecreasing) and
$$
 w(k)\sim k/\ell(k),\qquad
 \ell(x)=\exp(\log x/\log\log x)
$$
for large arguments. All logarithms are natural.

**Theorem.** Almost surely there exists a random integer $c$ such that the proportion of visits outside $\{c-1,c,c+1\}$ tends to zero. More precisely the empirical law converges, with possible limits a translate of $(1/4,1/2,1/4)$ or $(1/2,1/2)$. The assertion about possible limits is an inclusion. No positive probability is claimed for the two-point alternative.

This answers the occupation question in [Basdevant, Schapira and Singh](https://arxiv.org/abs/1207.2238), after the example with exponent $\log x/\log\log x$. I use [Qin, Theorem 1.1 and (4)](https://arxiv.org/abs/2612.44698) for recurrence with these weights. In particular every finite excursion requested below returns almost surely. Recurrence alone allows arbitrarily small limiting frequencies.

[Feng-Yuan Kuang, #18611](https://github.com/OpenRSI-Foundation/physics-commons/issues/18611) proves sufficiency of a logarithmic-power tail outside **five** fixed sites and gives an unconditional lower bound on leakage. I use the outgoing clocks and adapt the last ratio argument of [that proof, §§1,5,6](https://github.com/fykuang02/open-problem/blob/a2b57f158bf72d628f982c724bd1670ef3d10e1c/problems/PC-91704/README.md). The new steps here are a barrier on a fresh half-line, synchronization of edge clocks on a finite interval, and exclusion of several competing components by comparing close ordered time-lines. The barrier gives an interval of random finite length. Reducing its length is essential.

Put $H(x)=\log\log x$, $W(k)=\sum_{j<k,\ j\ge1}1/w(j)$. We use
$$
 W(x)\sim \ell(x)H(x),\qquad
 W(x/\log^a x)/W(x)\to e^{-a},\qquad
 [W(cx)-W(x)]/\ell(x)\to\log c.                         \tag{1}
$$
Integer rounding is understood. For the first two assertions use $(\ell H)'=(\ell/x)(1-1/H+1/\log x)$ and the change in $\log\ell$ over a log interval $aH$. The third follows by summation on a fixed ratio interval, uniformly for $c$ in compact subsets of $(0,\infty)$. In particular a relative $o(1)$ in $w$ is sufficient. Monotonicity and regular variation also give $w(xu)/w(x)=u+o(1)$ uniformly for bounded $u\ge0$ with arguments rounded up to at least 1.

Use $Y_{ij}$ for the sum of $1/w(L_j)$ just before steps $i\to j$. The difference between the two outgoing sums at each site is a martingale with expected total squared increments at most $2\sum_k 1/w(k)^2<\infty$, since the arrival indices in each direction are distinct. This bound works conditionally from a stopping time. The same estimate holds for either sum minus its compensator $\sum_{X_m=i}1/(w(L_{i-1}(m))+w(L_{i+1}(m)))$. All clock errors at fixed sites are bounded almost surely. Arrivals give $W(L_i)$ up to the initial visit.

## 2. A positive chance of a permanent one-sided barrier

Translate a first hit of a positive integer to site 0. All sites strictly to its right are fresh. Write $e_j$ for the number of steps $j\to j+1$ since this hit ($j\ge0$) and $l$ for steps $0\to-1$. Left and right traversals of each edge alternate. For $j\ge1$, arrivals at $j$ from its right are at most $e_j$, and are exactly $e_j$ when at $j$ after returning from that side.

Fix $T_i=2^i T$ for $i\ge1$ with large integer $T$. Choose $K$ arbitrarily large thereafter so that $B(x)=x/(\log x)^{1/10}$ increases and $B(x)\le x/T_1$ for $x\ge K$. Wait until the return from the $K$-th right excursion, requiring the first $K$ departures from 0 all to go left and immediate returns from 1 on the first $K$ visits to 1. The first requirement has probability at least $2^{-K}$, and each required return has conditional probability at least $1/2$. Between requirements all waiting times are finite by recurrence. Thus the prefix has probability at least $4^{-K}$ and ends at $e_0=K,l\ge K,e_1=0$.

We claim that with conditional probability bounded below uniformly after this prefix, forever
$$
 l\ge e_0/2,\qquad e_1\le B(e_0),\qquad
 e_i\le e_{i-1}/T_i\quad(i\ge2).                       \tag{2}
$$
Stop at the first violation, including that step in clock estimates. Write $A_t(m)=\sum_{j=1}^m 1/w(tj)$ for integer $t\ge1$. Then
$A_t(m)\le W(tm+1)/t$, by grouping into blocks of length $t$. On a step $i+2\to i+1$ returning for the $j$-th time, at least $T_{i+1}j$ arrivals from $i$ have occurred if $i\ge1$. Thus the clock from that side is bounded by $W(e_i+1)/T_{i+1}$. At the first failure of the outward bound at $i\ge1$,
$$
 (1-1/T_{i+1})W(e_i+1)\le Y_{i,i+1}.                   \tag{3}
$$
Here $Y$ counts only steps after the prefix. The sites $i+1$ in (3) were fresh at its end. For (3), the full incoming clock is $W(L_{i+1})\ge W(e_i+1)$, and the right-hand returns have just been bounded.

For $i\ge2$ write $t=T_{i-1}=T_i/2$ and $m=e_{i-1}$. At the $j$-th step $i\to i-1$ the destination has been visited at least $tj$ times. Indeed $e_{i-1}\ge j$ and $e_{i-2}\ge t e_{i-1}$ just before the step (for $i=2$ use $e_1\le e_0/T_1$). There are at most $m$ such steps. Thus the inward clock up to stopping satisfies
$$
 Y_{i,i-1}\le A_t(m)\le W(tm+1)/t.
$$
For an early first outward step at $i$, meaning one taken with $m\le T_i^2$, the probability up to the first violation is at most
$$
 w(1) W(T_{i-1} T_i^2+1)/T_{i-1}.
$$
Indeed stop also at that first exit or as soon as $m>T_i^2$. The increment that raises $m$ is an arrival at $i$, so the inward clock still has at most $T_i^2$ summands. Truncate at deterministic times and use equality of expected outgoing clocks. The first exit costs $1/w(1)$. Since $W(x)\le C x^{1/4}$, this bound is $O(T_i^{-1/4})$, summable in $i$ with sum tending to zero as $T\to\infty$.

At a later violation, $m>T_i^2$ and $e_i>m/T_i>T_i$. By slow variation $W(2x)/W(x)\le 2^{1/4}$ for every sufficiently large integer $x$. Iterate this with $x=e_i+1$, using monotonicity and $tm+1\le tT_i(e_i+1)$, to get
$$
 \frac{W(T_{i-1}m+1)}{W(e_i+1)}
 \le (2tT_i)^{1/4}=T_i^{1/2}.
$$
After division by $t$, the ratio of the inward clock to $W(e_i+1)$ is at most $2/\sqrt{T_i}$. Thus (3) requires an outgoing-clock difference at least $W(T_i)/2$ for all sufficiently large $T$. The conditional square bound of §1 and the maximal inequality bound the late failure probabilities by $C/W(T_i)^2$. Their sum over $i\ge2$ tends to zero since $W(2^k)$ grows faster than every power of $k$.

At 0 and 1 impose an absolute bound $D$ on both cumulative outgoing-clock differences after the prefix, with failure probability as small as desired by first choosing $D$ large. At 0, the right clock after the prefix is at least
$$
 W(e_0+1)-W(K+1)-o(\ell(e_0)).
$$
Indeed for visits to 1 coming from 2 the charge per arrival at input $j$ is at most $1/w(j)$. The number charged up to input $j$ is at most $B(j)$, zero before $K$. Cover $[K,x]$ by the consecutive blocks $[u,2u)$, $u=2^j K$, truncated at $x$. Each costs at most $B(2u)/w(u)$. For $u\le\sqrt{x}$ this is bounded by $2u/w(u)$, summable over those blocks by comparison with $\sum_{u/2<k\le u}1/w(k)$. For $u>\sqrt{x}$ the same comparison gains a factor $O((\log x)^{-1/10})$. Thus the charge is $O(W(2\sqrt x)+W(2x)/(\log x)^{1/10})=o(\ell(x))$ at input $x$. This follows since each upper block $[u,2u]$ costs $O(\ell(u)/(\log u)^{1/10})$, and one can sum $\ell(u)$ over such blocks by (1). The left clock is at most $W(l+1)-W(K+1)$. At a first failure of $l\ge e_0/2$ this contradicts (1) for large $K$.

At 1 the clock of returns $1\to0$ is at most $(2/3+o(1))W(e_0+1)$ as follows. Index these returns after the prefix by $1\le j\le e_0-K$. Before return $j$ the input is $K+j$, there have been $K+j-1$ previous returns from 1 and all $l\ge (K+j)/2$ left excursions have returned. Counting the first visit gives a destination count at least $\lceil 3j/2\rceil$. For $j=2r-1,2r$ the two reciprocals are bounded above by
$$
 \frac1{w(3r-1)}+\frac1{w(3r)}
 \le \frac23\left(\frac1{w(3r-2)}+\frac1{w(3r-1)}+\frac1{w(3r)}\right).
$$
Complete a last pair if needed and use (1) at a bounded dilation of $e_0$. At a first failure of $e_1\le B(e_0)$ the left side of (3) is at least $((1-1/T_2)e^{-1/10}-o(1))W(e_0+1)$, larger than this bound plus $D$. All little-oh estimates used to exclude a first failure are uniform for $e_0\ge K$ as $K\to\infty$. Thus (2) has the required probability.

The total time beyond site 1 is at most $2\sum_{j\ge1}e_j=O(B(e_0))$. The event of a logarithmic-power bound on the right tail beyond **some** fixed site consequently has conditional probability bounded below at every fresh positive record. The hitting times go to infinity almost surely. Convergence of conditional probabilities to the indicator of this event gives probability one. Reflection gives the left bound. Almost surely a finite interval contains all but $O(n/(\log n)^{1/10})$ visits.

## 3. A common time and the empirical limit set

Work on a full probability event for all fixed finite boxes. Enlarge the interval from §2 by several sites. For each fixed $i$ we have
$$
 L_i(n)=n^{1-o(1)}.                                      \tag{4}
$$
In fact some site in the finite interval has a linear count, and for neighbours $i,j$ the compensator estimate in §1 gives $W(L_j(n))\ge (L_i(n)-2)/(2w(n+2))-O(1)$. A lower bound $L_i\ge n\exp(-A H(n)^d)$ gives $L_j\ge n\exp(-B H(n)^{d+1})$ for large fixed $B$ depending on $A,d$. This follows from (1) and the derivative of $\log\ell$ with respect to $\log n$, asymptotic to $1/H(n)$. Iterate across the fixed box, allowing different starting sites at each time.

Write $a_i(m)=w(L_i(m))$. On $[n,2n]$ the clock
$$
 T_i=\sum_{m:X_m=i}\frac1{a_i(m)(a_{i-1}(m)+a_{i+1}(m))}
$$
has increments differing from those of $T_j$ for adjacent $j$ by $O(n^{-3/2+o(1)})$ uniformly on subintervals. Indeed for steps $i\to j$ sum $1/(a_i a_j)$, with compensator $T_i$. On dyadic blocks stop unless the local weights involved exceed $n^{1-\eta}$, with arbitrary small fixed $\eta>0$. The bounded differences inequality and Borel–Cantelli bound the martingale error by $O(n^{-3/2+3\eta})$, and (4) eventually removes stopping. Reverse traversals alternate, with decreasing summand, so the two sums differ by at most $n^{-2+2\eta}$. Countably many $\eta$ and covering by dyadic blocks give the assertion. Use a single reference clock $T=T_0$. Monotonicity and summation by parts give, in any fixed box and on all these subintervals,
$$
 \Delta L_i=\int a_i(a_{i-1}+a_{i+1})\,dT+O(n^{1/2+o(1)}).       \tag{5}
$$
Here the integral denotes the pre-step sum. Counts of departures and arrivals differ by at most one on an interval. For a single directed count $i\to j$ the corresponding integrand is $a_i a_j$, by the same argument.

Let $x_i(n)=L_i(n)/n$ on the box, with zero extension when computing limiting quantities. Its limiting sum is one. The function
$$
 Q(x)=\sum_i x_i(x_{i-1}+x_{i+1})
$$
is bounded away from zero along the tail. Some site has a positive fraction of the visits and its neighbours together have at least as many up to a bounded error. The box includes these neighbours.

On compact intervals of $u>0$ take subsequential uniform limits of $L_i(\lfloor nu\rfloor)/n$ by interpolation and compactness, writing the limit as $y_i(u)$. The sum is $u$, including when a fixed larger box is used. By (5) and regular variation, the positive measures $w(n)^2\,dT/n$ have bounded mass on compact intervals (sum (5) and use the lower bound on $Q$). Any weak limit $\mu$ satisfies
$$
 dy_i=y_i(y_{i-1}+y_{i+1})\,d\mu,\qquad du=Q(y)\,d\mu.
$$
One can test (5) first against smooth compactly supported functions by summation by parts. It follows that all log-time limits of $x$ solve
$$
 \dot x_i=x_i(b_i/Q(x)-1),\qquad b_i=x_{i-1}+x_{i+1},\qquad
 \dot Q=2\sum_i x_i(b_i-Q)^2/Q.                         \tag{6}
$$

The stationary laws in $Q>0$ consist of separated blocks of two or three consecutive positive sites. At an endpoint of a positive block the next entry is $Q$, and positivity at a fourth site would contradict the equation at the third. In a two-site block both entries are $Q$. In a three-site block the middle is $Q$ and the outer entries sum to $Q$. With $k$ blocks, $Q=1/(2k)$.

Consequently $Q(x(n))$ converges to one such value and all limit points are stationary. Here are details. On any closed band of positive $Q$ avoiding the finite stationary values, the derivative in (6) has a positive minimum on the limiting simplex. Uniform convergence of shifted paths to the set of solutions on every fixed log-time window rules out arbitrarily late downward traversals of any strictly interior sub-band. Indeed a traversal of length at most one contradicts monotonicity in a limiting window, and on longer traversals every complete unit window in the band gains a fixed amount, while a last fraction loses $o(1)$. Two distinct limit values would give such traversals. A limiting path with constant $Q$ is stationary by (6). In particular
$$
 \sup_{n\le m\le C n}|x(m)-x(n)|\to0                    \tag{7}
$$
for every fixed $C>1$ in each fixed box. The rest of the argument must rule out $k\ge2$, even if individual blocks move.

## 4. Ordered time-lines and close pairs

Use independent unit exponential variables $\xi_{ij}(r)$ for the $r$-th step from $i$ to $j$. At vertex $i$ merge the two increasing clock lists with partial sums
$$
 U_{ij}(m)=\sum_{r=1}^m \xi_{ij}(r)/w(L_j\text{ just before step }r\text{ from }i\text{ to }j).
$$
This is the usual paused-clock construction. The count of the unchosen neighbour cannot change before return to $i$. Memorylessness gives the prescribed walk. I use the ordering of Tarrès as stated in [Basdevant, Schapira and Singh, §3, Lemma 3.2](https://arxiv.org/abs/1201.0658), with initial weight sequence shifted to account for the added 1. Reducing the first right exponential at a vertex increases weakly the number of right departures in every fixed local departure prefix, at every vertex. One may read the lemma at the next visit to the vertex. For finitely many such changes compose the comparisons.

Suppose with positive probability $k\ge2$, with $k$ and a sufficiently large finite box $I$ fixed. Enlarge it to include buffers around the finite interval in §2. Vary the first right exponentials at every vertex of $I$ by subtracting a common real parameter $t$. Condition on all other exponentials and on the transverse coordinates of this finite vector. On any bounded interior parameter interval the conditional density is positive. By Fubini we can fix the remaining data and a bounded positive-length measurable set $E$ of successful parameters. For almost every pair in $E^2$ all intermediate mixed vectors are regular, recurrent and tie-free, and the ordering applies. Indeed for any subset of coordinates replaced, the linear map from the transverse coordinates and the two parameters to the mixed vector has full rank (take the two parameters equal to see surjectivity). We will only use finite samples with all these comparisons valid.

By restricting $E$ further we have uniform versions of (4), (7), proximity to the stationary set, and the estimates (5) giving the directed crossing lower bounds below, by Egorov's theorem. Use a fixed larger box whenever needed. First right clock costs per unit exponential at sites of $I$ also have a uniform positive lower bound, since the first right steps are finite in number and occur at finite times. The independent exponential lists, with first terms omitted, have uniformly $(1+o(1))m$ sums on all consecutive segments of length $m\ge N^{1/3}$ among the first $4N^2$ terms, and individual terms $O(\log N)$, by exponential tails and a union bound along dyadic $N$. These facts hold for the fixed data by Fubini, and bounded changes of first terms do not matter.

For each large dyadic $N$ pick two parameters in $E$ separated by at least $N^{-1/4}$, giving a base path $X$ and a more rightward path $Y$. They can be chosen so that for every $i\in I$ the difference in the right counts after $l$ departures satisfies
$$
 0\le d_i(l)=R_i^Y(l)-R_i^X(l)\le l N^{-1/20}
 \quad(N^{0.9}\le l\le 3N^2).                          \tag{8}
$$
Indeed take $\gtrsim N^{1/4}$ disjoint ordered pairs with this spacing and all mutual comparisons valid. This is possible by packing a positive-measure set (sample from separated positive-measure pieces). At each index the differences telescope to at most $l$. On a multiplicative grid of mesh $N^{-1/20}/10$ at most $O_I(N^{1/10}\log N)$ pairs have some difference above $l N^{-1/20}/2$ at a grid point. Interpolation using the unit step bound gives (8).


**Time for short windows.** Use as index $n$ the number of visits of the base path to $I$, stopping at the corresponding arrival. This index is asymptotic to ordinary time by §2, uniformly by shrinking $E$ as above. All occurrences of $a_i$ in the comparison below refer to the base path at that index, with the pre-arrival value for a site that is about to change. We take $N\le n\le N^2$, allowing a fixed enlargement of the range for estimates. In any window of $\lceil n N^{-1/50}\rceil$ such visits beginning at index comparable to $n$, each fixed directed edge within the enlarged box is crossed at least $n N^{-1/50-o(1)}$ times. Indeed apply (5) between the actual stopping indices (cover by boundedly many dyadic intervals). Summing over $I$ gives the window length on the left and at most $O_I(n^2)\Delta T$ plus $O(n^{1/2+o(1)})$ on the right. Use the directed version of (5) and (4) for the lower bound. All constants and little-oh errors for the base paths can be made uniform on $E$ using the countable tail estimates just proved. This comparison is deterministic once the two paths are chosen, so it requires no martingale estimates conditional on selecting the pair. A long outside excursion need not contain any crossings in the box. Using the visit index avoids this problem.

## 5. Exact clock differences at a weight jump

Put $b(r)=1/w(r)$, $J(r)=b(r)-b(r+1)\ge0$. For $i\in I$ let $D_i$ at a base time be
$$
 (U^X_{i,i+1}-U^Y_{i,i+1})(r_i)
 +(U^Y_{i,i-1}-U^X_{i,i-1})(l_i),
$$
where $r_i,l_i$ are **base** directional counts. This is nondecreasing. In fact by the time of the $s$-th visit to $j$, the number of arrivals from its right is $R_j(s-1)+1_{\{0>j\}}$, and likewise for the left using left departures and $1_{\{0<j\}}$. Thus at a fixed arrival index from the left, the destination count before the step is larger in $Y$ than in $X$ or equal. For arrivals from the right it is smaller or equal. This also proves termwise ordering of the costs. We only need these orders inside the buffer, and they hold at all sites.

The first right change contributes at least $c N^{-1/4}$ at every site in $I$ by time $N$. Separate its direct contribution using
$\xi_X b_X-\xi_Y b_Y=(\xi_X-\xi_Y)b_X+\xi_Y(b_X-b_Y)$ for right steps. All other contributions can be expanded into **distinct** summands indexed by a jump $J(s)$ and an incoming directional index. Specifically the $s$-th visit to $i$ takes its count from $s$ to $s+1$. The two paths differ by $d_i(s-1)$ in the number of arrivals from each side through that visit, in opposite directions. The difference of the two prefixes on each side gives a consecutive segment of exactly $d_i(s-1)$ incoming indices. In $D_{i-1}$ and $D_{i+1}$ respectively this contributes $J(s)$ times the sum of the corresponding exponentials, as soon as the base directional counts include these indices. This follows by expanding $b(p)-b(q)=\sum_{p\le s<q}J(s)$ for $p\le q$. Different jumps can use the same exponential with different $J(s)$, exactly as in this sum.

Quantify this transfer when the $s$-th visit is at base index $n$ and $i$ has both neighbours in $I$. Write $a_-,a_+$ for their current weights. Let $D=D_i$ immediately before this arrival (the outgoing counts at $i$ are still those after $s-1$ departures). Then
$$
 d=d_i(s-1)\ \ge\ (1-o(1))\,D/(1/a_-+1/a_+).           \tag{9}
$$
To verify it put $r=R_i^X(s-1)$, $l=s-1-r$. The two base terminal clock sums at $r,l$ differ by at most the next waiting cost on the lagging side. In $Y$ apply the same observation at $r+d,l-d$. Consequently
$$
 D\le U^Y_{i,i+1}(r+d)-U^Y_{i,i+1}(r)
     + U^Y_{i,i-1}(l)-U^Y_{i,i-1}(l-d)
     +\text{two terminal errors}.
$$
All relevant costs in both paths have denominators $(1+o(1))a_\pm$. For clarity, by (8) the needed directional indices lie within $O(nN^{-1/20})+O(1)$ of the base indices. For the $Y$ costs, use the arrival-prefix formula at the destination. The prefix at any fixed number of local visits changes by at most the bound (8). In the preceding and following windows of $\lceil nN^{-1/50}\rceil$ box visits each relevant base prefix grows by more than these displacements, by the short-window estimate. Thus the local destination levels for those indices in both paths are between the base window endpoint levels. Their relative change is $o(1)$ by (4), giving the denominator claim by regular variation. In particular both outgoing counts are large. Terminal errors are $O(n^{-1+o(1)})$. Using first the individual exponential bound, $D\ge cN^{-1/4}$ implies $d\ge N^{2/3}$ for large $N$. Now the uniform segment-sum estimate gives (9). Both incoming segments from the jump are credited by the end of the following short window, by exactly the same bracketing.

The size used below is $D_i/a_i$. A fraction $1-w(s)/w(s+1)=J(s)/b(s)$ of this size is lost locally when $L_i$ increases. By (9), division of the two new contributions by the respective destination weights of this transfer gives at least $1-o(1)$ times the lost size, split in fractions
$$
 p_{i\to i-1}=\frac{a_+}{a_-+a_+},\qquad
 p_{i\to i+1}=\frac{a_-}{a_-+a_+}.                     \tag{10}
$$
For example the transfer to $i-1$, divided by the local loss, is bounded below up to $1-o(1)$ by
$$
 \frac{d J(s)/a_-}{D J(s)}
 \ \ge\ \frac{1-o(1)}{a_-(1/a_-+1/a_+)}
$$
for a positive jump. A zero jump needs no transfer. The proportions are reversed relative to the walk. Denominators may be evaluated at delivery because of the short-window bound. Formula (10) uses the actual jumps $J(s)$, so no local derivative of the weight is assumed.

## 6. Survival between two components

Here are details of the cut argument. They also explain why a small loss in (9) is permissible on the long interval of comparison.

Maintain nonnegative accounts at the sites of a selected interval strictly inside $I$. At time $N$ start any needed accounts with $cN^{-1/4}/a_i$ from the direct contributions. At a visit to $i$, retain the fraction $w(s)/w(s+1)$ of its current account. Send the complementary fraction, multiplied by $1-\varepsilon_N$ with $\varepsilon_N\to0$, in the proportions (10) to neighbours inside the interval. Hold transfers until the end of the following short window, discarding any sent outside. Active accounts are always bounded by the current $D_i/a_i$. Indeed multiplying by $a_i$ keeps the retained numerator unchanged, and each delivery is funded by its own distinct jump summands by §5. Pending transfers remain counted at the receiving site for the total, and do not transfer further before delivery. This delay requires no factor for the recipient's intervening visits since we used its weight at delivery. At any terminal time $n$ the sum of active and pending accounts is at most $n^{-1+o(1)}$. To see this, the total unnormalized funding including pending items is bounded by $\sum_{i\in I} D_i$ one short window later. Each directional sum through $O(n)$ indices is $O(\log N)W(O(n))=n^{o(1)}$, since arrival counts increase strictly. All denominators are $n^{1-o(1)}$ or larger by (4).

Choose the first two blocks from the left in the stationary description. Each has total mass $2q$ with $q=1/(2k)$. We retain an interval $[u,v]$ where $u$ is the rightmost substantial site of the first block and $v$ the leftmost substantial site of the second. More explicitly, at dyadic indices choose a stationary approximation within $o(1)$, with its blocks ordered spatially. Their identification is unambiguous up to endpoint errors. Indeed the cumulative mass endpoints of each block are fixed multiples of $2q$ and its entries are obtained by intersecting successive cumulative mass intervals with $[2(j-1)q,2jq]$. Thus each labelled block vector changes by $o(1)$ in a doubling by (7). Use a small fixed $\delta<q/20$. Initially mark entries of each block of size at least $2\delta$. Thereafter mark an unmarked entry once its size is at least $2\delta$, and unmark a marked one once its size is below $\delta$, at dyadic inspections only. Each marked set contains the centre and at least one adjacent entry, or both sites of a two-site block. The selected endpoints are the last and first marked indices respectively. They are separated by at least one intervening site.

On a doubling with fixed endpoints the outward neighbour $u-1$ has mass at least $q-2\delta-o(1)$ and the inward neighbour $u+1$ at most $2\delta+o(1)$, and symmetrically at $v$. For a three-site block, if the marked endpoint is its centre the other leaf has mass at least $q-2\delta$, so the displayed lower bound also covers this case. Consequently the fraction lost outward in (10) is at most $C_q\delta+o(1)$. During such a period, at a jump at $i$ the total including pending transfers decreases by at most the fraction
$$
 (\varepsilon_N+C_q\delta+o(1))(1-w(s)/w(s+1)).
$$
Over the entire run the sum of the second factors is bounded by $\sum_{i\in I}\log(a_i(N^2)/a_i(N))=O_I(\log N)$, by telescoping. This estimate applies also during the short transition periods described next.

There are $o(\log N)$ changes of marks, uniformly for the chosen base paths. Each repeated change of the same mark needs a variation of at least $\delta$, and the sum of variations on the dyadic grid is $o(\log N)$ by (7). An endpoint moves at most one site at a time. Indeed a marked endpoint and its adjacent marked site have masses bounded below at the next inspection, up to $o(1)$, and a block occupies at most three consecutive sites. A disappearing endpoint next to a centre leaves that centre marked. A newly marked site farther inward is adjacent to the previous endpoint.

Expansions can be made immediately with zero new accounts. For a contraction, delay dropping the old endpoint $u$ by one doubling $[n,2n]$, keeping the old and new sites throughout. At the change the new site $u+1$ has mass $2\delta+o(1)$, $u$ has mass $q+o(1)$ and $u-1$ mass $q-2\delta+o(1)$. These persist for the doubling by (7). In particular the old cut still loses only $O_q(\delta)+o(1)$ outward. A fixed positive fraction of the accounts held at $u$ at the start survives at $u+1$ by the end. Pending amounts arrive before $1.1n$, weights at these two sites grow by bounded factors, and the retained fraction at $u$ from $1.1n$ to $1.8n$ tends to $1.1/1.8$. Thus a fixed fraction is sent inward and delivered before $2n$ and at least a fixed fraction of that remains there. The argument at $v$ is identical.

For precision, accounts elsewhere at the start of this transition can be tracked separately by linearity. They survive at least up to the ordinary loss estimate until the drop. If they reach the dropped site near the end, we also need to control that loss. The only entry into a dropped site from the retained interval is from its newly marked neighbour. At the start of a contraction make this new site a one-way boundary for these other accounts, discarding its outward transfers. Its next inward neighbour has mass $o(1)$, while its outer neighbour has mass $q+o(1)$, so this is within the ordinary loss estimate. Pending transfers already aimed at the dropped site at the start were counted there. For amounts initially there use only the single inward transfer and retention just proved. The same bookkeeping works at both ends simultaneously, since the retained endpoints are distinct. Hence each transition costs at most a fixed extra multiplicative factor bounded away from zero. A change at the final index requires no action.

The initial size is at least $c' N^{-1-1/4}$ since $w(m)\le C m$. With $N$ dyadic the preceding estimates give at $N^2$ a size at least
$$
 c' N^{-5/4-C_{I,q}\delta-o(1)}.
$$
Here $\log(1-x)\ge-2x$ for small $x$, the constant is independent of sufficiently small fixed $\delta$, and the transition factors contribute $N^{-o(1)}$. Choose $\delta$ so $C_{I,q}\delta<1/2$. This contradicts the upper bound $N^{-2+o(1)}$. The assumed positive probability of more than one block is impossible. Only the base path needs the moving-cut estimates. The comparison uses a second path for the ordered clocks and never aligns its ordinary time with that of the base path.

## 7. One block cannot keep moving

A single limiting block has either two entries $1/2$ or a centre $1/2$ and two leaves with sum $1/2$. To preclude drift along the latter family fix a possible centre 0 by translation and an interval $[s,t]$ on which both leaf counts $A=L_{-1}, B=L_1$ are at least $\eta n$ at time $n$, for fixed $\eta>0$. Uniformly on such intervals as $s\to\infty$, the centre has count $(1/2+o(1))n$, and all other fixed sites outside these three have $o(n)$ counts. This follows from proximity to the one-block set. We claim
$$
 \left|\big[W(A)-W(B)\big]_s^t\right|=o(\ell(t)),           \tag{11}
$$
uniformly in the length of such an interval. Here and below brackets denote the difference of endpoint values.

Let $C=L_2$. On a doubling $[u,2u]$ inside the interval, (5), divided by $a_2$ via summation by parts, gives
$$
 W(C(v))-W(C(u))=\int_u^v (a_1+a_3)\,dT+O(u^{-1/2+o(1)}),\qquad u\le v\le2u .
$$
For this division one may equivalently take the increments of the arrival count in (5) and use the pre-step values $1/a_2$, giving exactly the left side. The same holds for $L_0$. Since $(a_1+a_3)/(a_1+a_{-1})\le1-c_\eta$ for some $c_\eta>0$, (1) at the centre gives
$$
 W(C(v))-W(C(u))\le ((1-c_\eta)\log 2+o(1))\ell(u).
$$
Choose $1/2<\rho<1$ and $b>0$ small enough that $e^{-b}\log(2\rho)>(1-c_\eta)\log2$. If $C(2u)\ge u/(\log u)^b$ and $C(2u)>2\rho C(u)$, summing over the final ratio $2\rho$ contradicts the display by (1), since $\ell(u/(\log u)^b)/\ell(u)\to e^{-b}$. Thus
$$
 C(2u)/(2u)\le \rho C(u)/u+O((\log u)^{-b}).
$$
For a last partial doubling use a larger fixed ratio in place of $2\rho$ to obtain $C(v)/u\le O(C(u)/u+(\log u)^{-b})$. By reflection this applies to $L_{-2}$ as well.

Exchange the two outgoing sums at 0. The only other arrivals at the leaves come from $\pm2$. For a full or last partial doubling their weighted contribution on the right is bounded by
$O(\ell(u)(C(u)/u+(\log u)^{-b}))$ since $B\ge\eta u$, and similarly on the left. Iterating the contraction over $u=2^j s$ gives (11). In detail, the initial terms are bounded by $O(\ell(t)(C(s)+L_{-2}(s))/s)=o(\ell(t))$. Swapping the remaining geometric sum costs a bounded factor since $\ell(2u)/\ell(u)\to1$ and $\rho<1$. The resulting $\sum_{u\le t}\ell(u)/(\log u)^b$ is $o(\ell(t))$ by the dyadic estimate in §2, with arbitrary $b>0$. Bounded clock errors are harmless.

The limit set of the empirical vector is connected because successive increments vanish in a compact box. The one-block set is a finite chain of line segments meeting at the two-site laws. If there are two limit points, there is a nontrivial interior subsegment on one side of equal leaf shares traversed in the direction away from equal shares arbitrarily late. To see this, use the empirical mean of the site index in the fixed box as coordinate. On each segment it is strictly increasing with the right share, and the segment endpoints for centre $i$ have means $i-1/2,i+1/2$. Thus one can use last and first passages between two interior mean levels. Both leaves stay uniformly positive there. By (1),
$$
 W(A)-W(B)=\ell(n)(\log(A/B)+o(1)).
$$
The absolute value gains a fixed positive multiple of $\ell(t)$ on those traversals, contradicting (11). There is therefore one limit. For an interior limit take $s$ large with both leaves permanently positive in fraction, let $t\to\infty$ in the bound (11), then $s\to\infty$. The ratio must tend to one. Either remaining endpoint is already supported on a fixed pair, completing the proof.
