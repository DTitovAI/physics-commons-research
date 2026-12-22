# The limiting stationary current of multi-floor TASEP

## 1. Result and model

Consider [PC-90603](https://openrsi.foundation/openrsi-physics/commons/p/PC-090603/). At sites $1,\ldots,N$ with capacity $c$, one particle moves from $i$ to $i+1$ at rate 1 exactly when $q_i>q_{i+1}$. Input at rate $\alpha$ is accepted when $q_1<c$, and output at rate $\beta$ when $q_N>0$. All attempt clocks are independent. Write $J_N$ for the stationary current. For $k\ge1$ let $\phi(r,k)=\lim_{M\to\infty}J_M(r,1;k)$, and set $\phi(r,0)=0$.

**Theorem.** For each fixed integer $c\ge 2$ and all $0<\alpha,\beta\le1$,
$$
\lim_{N\to\infty} J_N(\alpha,\beta;c)=
\max_{1\le\ell\le c}\min\{\phi(\alpha,c-\ell+1),\phi(\beta,\ell)\}.
\tag{1}
$$
This proves the flux assertion of [Baryshnikov and Stolyar, *Multi-floor generalization of TASEP*, version 2, §5.1, (6) and Conjecture 10(i)](https://arxiv.org/pdf/2603.13610) on the stated domain, including ties. Call this source **BS**. We use its one-sided theorem, specified in §3. We make no assertion about the other parts of Conjecture 10.

The idea is to bound the stationary current by the growth of deterministic height profiles over a time short enough for the two ends to be treated separately. Constant integer occupancies give upper bounds. Occupancies alternating between neighboring integers give lower bounds. The two finite lists of bounds have the same optimum.

## 2. Heights, time blocks and localization

Choose integer heights $H_0,\ldots,H_N$ with $q_i=H_{i-1}-H_i$. A successful ring at cut $i$ increments $H_i$ by 1 and changes no other height. The respective tests are
$$
H_0-H_1<c,\qquad H_{i-1}+H_{i+1}>2H_i\quad(0<i<N),\qquad H_{N-1}>H_N.
$$
Each map commutes with integer vertical translations and preserves coordinatewise order. At contact in the height being updated, success for the smaller profile implies success for the larger one. Away from contact integrality suffices. The same comparison allows a larger capacity or extra input attempts for the larger profile. In particular, at equal parameters and clocks the sup distance between two profiles cannot increase.

For any deterministic admissible profile $x$, start at $H(0)=x$ and put $\Delta_i=H_i(T)-x_i$. For each finite $N$ and each $T>0$,
$$
\frac{\mathbb E\min_{0\le i\le N}\Delta_i}{T}
\ \le\ J_N\ \le\
\frac{\mathbb E\max_{0\le i\le N}\Delta_i}{T}.
\tag{2}
$$
Indeed, in each successive time block of length $T$ run a comparison process from the same $x$ with the clocks of that block. By induction, after $b$ blocks the actual profile lies between $x$ translated by the sum of the $b$ comparison minima and $x$ translated by the sum of the $b$ maxima. Take expectations at cut 0, divide by $bT$, then send $b$ to infinity at fixed $N,T$. Every state can drain to empty, giving one recurrent class, and the mean accepted input per time converges to $J_N$. In particular (2) requires no mixing estimate uniform in $N$.

Reflection with particle-hole exchange sends $H_i$ to $H_{N-i}-ci$. Its new occupancies are $c-q_{N+1-i}$, it swaps the two end rates and reverses the list of increments.

Take $T=N/32$ from now on when doing interval comparisons. Couple an interval and a left-input half-line that agree initially on heights $0,\ldots,N$ and share clocks there up to cut $N-1$. For a discrepancy from cut $N$ to reach any $i\le\lfloor N/2\rfloor$ by $T$, the distinct interior clocks at
$N-1,N-2,\ldots,\lfloor N/2\rfloor$ must ring in that order at some increasing times. The expected number of such tuples is $T^d/d!$, $d=N-\lfloor N/2\rfloor$, so the failure probability is exponentially small. We use this for $N\ge2$. Reflection gives the right half. The same ordered-ring estimate on growing intervals justifies the half-line graphical construction and continuity of its finite-time local expectations in the initial law. Only the remote boundary matters when extending a prefix.

## 3. One-sided input

Let $L(r,k)$ be the lower invariant law on sites $1,2,\ldots$ at input $r$ and capacity $k\ge1$. Here and below stochastic ordering of **occupancies** is distinct from ordering of heights. Occupancy order is preserved by common clocks. For example, if only the lower process jumps across a bond, the upper process must have a strictly larger destination occupancy. If only the upper jumps, its source must be strictly larger. Inputs preserve order, also under an increase of their rate. Thus the law from empty increases in time to the minimal stationary law $L(r,k)$, by compactness and local continuity.

In any stationary half-line law $\mu$ the flux is
$$
F_r(\mu)=r\,\mu(q_1<k)=\mu(q_i>q_{i+1})\qquad(i\ge1)
$$
by conservation. In particular $F_r(L(r,k))=\phi(r,k)$ as in BS §§1.3, 2.1. To see the identification directly, compare from empty a finite interval with unit exit to the half-line using the next bond clock for the exit. The finite occupancy process is dominated on the common sites. This persists in stationarity. Every subsequential local limit of these interval stationary laws is half-line stationary by localization and so dominates the minimal law. This proves equality and convergence. The height comparison of §2 from zero, followed by the time and size limits in that order, also shows that $\phi$ is nondecreasing in capacity and input.

**Input from BS.** At each capacity $k$ there is a critical rate $a_k=\alpha_k^*$ in $(0,1]$ with
$$
\phi(r,k)=1/4\quad(r\ge a_k),\qquad
C=L(a_k,k)\ \text{has }q_i\in\{0,1\}\text{ eventually almost surely}.
\tag{3}
$$
For $k\ge2$ use [BS, §2.1, definition of effective floor and Theorem 1(i),(ii)](https://arxiv.org/pdf/2603.13610#page=6). The strict inequality $a_k<a_{k-1}$ puts the critical law itself on effective floor 1. At $k=1$ the occupations are already binary and the single-floor formula in §2.1 gives $a_1=1/2$.

Let $I(t)$ count accepted inputs on the half-line. Under $L(r,k)$,
$$
I(t)/t\longrightarrow\phi(r,k)\quad\text{in }L^1.
\tag{4}
$$
For detail, start empty at integer times $-m$ with two-sided clocks. At any fixed integer time the coupled values increase sitewise with $m$ to a configuration with law $L(r,k)$. The limits evolve consistently because a finite set over a bounded time has almost surely finite graphical dependence. The stationary unit-interval counts are therefore a shift-equivariant function of the iid blocks of clocks, hence ergodic. The ergodic theorem gives (4), with uniform integrability and the fractional last interval controlled by the Poisson attempts. Starting empty at 0 gives (4) as well. In the ordered coupling that process accepts every attempt accepted by the stationary process. The mean excess divided by $t$ tends to zero by convergence of the first-site law and time averaging.

## 4. Tail lemma and the critical starting law

For a stationary half-line law dominated by $C$ (possibly at a different input rate), consider the distribution seen from a uniform site in $1,\ldots,M$, extending by zeros at the left. Every subsequential local limit as $M\to\infty$ is translation invariant, supported on binary configurations by (3), and satisfies the full-line ordinary TASEP generator identity on cylinder functions. Indeed only a bounded number of translates of a fixed local function touch the input boundary. In this limit the mean of the indicator of $10$ on any fixed bond equals the original flux, by stationarity at every bulk bond.

We give the binary classification needed here. Let $p(x)$ be the probabilities of words of length $n\ge2$ in any such translation-invariant binary limit. Apply its generator identity to the block function $\log p$ on positive masses, assigned value 0 elsewhere. No zero-mass block can receive positive stationary inflow, by the identity for its indicator. At a fixed internal bond a word $x$ with $10$ changes to $y$ with $01$. Its contribution is bounded by
$$
p(x)\log\frac{p(y)}{p(x)}
\ \le\ p(y)-p(x)-(\sqrt{p(y)}-\sqrt{p(x)})^2.
$$
This follows from $\log z\le z-1$ at the square-root ratio. For zero source mass take the contribution to be zero, which still satisfies the bound. The first differences sum to zero at each bond by translation invariance, since $01$ and $10$ have equal probabilities. Each of the two boundary contributions is at most 1 in total. Indeed the conditional rate is at most one, the eligible boundary flip is injective, and each positive term is bounded by its target mass. Thus the sum of squared square-root differences over all internal bonds and all source words with $10$ at the bond is at most 2.

For any fixed subblock length $b$ and chosen internal bond in it, summing out the exterior can only decrease this bond's sum of squares. Apply the reverse triangle inequality to the two vectors of square roots indexed by the exterior. The $n-b+1$ placements have distinct chosen bonds and the same marginal. Hence the fixed marginal's defect is at most $2/(n-b+1)$, and is zero on letting $n$ increase. Every finite block is invariant under adjacent interchanges, hence exchangeable. Conditional on the number of ones in a length-$n$ block its first $b$ bits are sampled without replacement. Along a subsequence on which the empirical density converges in distribution to $\rho$, this yields a mixture of iid Bernoulli laws of density $\rho$ for all fixed $b$. The flux is $\mathbb E[\rho(1-\rho)]$.

For $C$ the flux is $1/4$, forcing $\rho=1/2$ almost surely. In particular the spatial averages converge locally to the fair iid law along the whole sequence. Simultaneous spatial limits preserve stochastic order, and so do their mixing densities, by testing increasing functions of finite empirical densities and passing to the limit. For laws dominated by $C$ these densities are therefore supported in $[0,1/2]$.

Two consequences are needed.

**Uniform prefix control.** Under $C$,
$$
D_N(q)=\max_{0\le i\le N}\left|\sum_{j=1}^i(q_j-1/2)\right|,
\qquad \mathbb E_C D_N=o(N).
\tag{5}
$$
Replace each summand by its average over the length-$b$ window starting there. On every prefix the total replacement error is at most $2kb$ by cancellation at the ends. Bound the maximum of the smoothed sums by the sum over $N$ absolute window averages. Divide by $N$ and take a limsup at fixed $b$. By the spatial convergence the result is bounded by the fair iid expected absolute window average of the centered bits, at most $1/(2\sqrt b)$. Let $b$ grow.

**Lowering the input rate.** Start with law $C$ and use $0<r\le a_k$. Its law decreases stochastically in time, since it is dominated after any time by the unchanged critical process and the semigroup preserves order. Its limit $U$ is stationary at $r$ and
$$
L(r,k)\ \le_{\rm st}\ U\ \le_{\rm st}\ C .
$$
Take simultaneous subsequential spatial limits of the three laws. Their ordered mixing densities lie in $[0,1/2]$, where $z(1-z)$ is increasing. The bulk identity gives $F_r(U)\ge F_r(L(r,k))$. The input identity gives the opposite inequality because $U$ dominates $L(r,k)$. Thus the currents agree. In a coupling from ordered initial states with laws $C$ and $L(r,k)$ at common rate $r$, the former accepts a subset of the latter's inputs. The mean deficit is $o(t)$ by convergence to $U$ and equality of currents. By (4), the process from $C$ also satisfies (4) at this reduced rate. This argument only requires equality of currents.

## 5. Half-line bounds from deterministic occupancies

Write $G_i(t)=H_i(t)-H_i(0)$ on the half-line. Conservation gives
$$
G_i(T)=I(T)+\sum_{j=1}^i(q_j(0)-q_j(T)).
\tag{6}
$$
From empty we have $G_i(T)\le I(T)$ simultaneously, with (4). This also holds for capacity zero with both sides identically zero.

For $k\ge1$ and **either** deterministic alternating start $0101\ldots$ or $1010\ldots$, we claim
$$
\mathbb E\left[\left(\phi(r,k)T-\min_{0\le i\le\lfloor N/2\rfloor} G_i(T)\right)_+\right]=o(N),
\qquad T=N/32.
\tag{7}
$$
First let $r\le a_k$ and start instead from $C$, independently of future clocks. The deficit for all $i\le N$ is bounded by
$$
|I(T)-\phi(r,k)T|+D_N(q(0))+
\max_{0\le i\le N}\sum_{j=1}^i(q_j(T)-1/2).
$$
The first two terms have expectation $o(N)$ by §4. The final term is increasing in the final occupancies and is nonnegative because the empty prefix is included. Their law is dominated by $C$, so (5) bounds its expectation by $o(N)$ as well.

To transfer the estimate, normalize both initial heights at cut zero to 0 and truncate the two starts to $N$ sites with common unit exit. Their initial sup distance there is at most $D_N(q(0))+1$ for the random critical start $q(0)$. Under common clocks their increments differ by at most twice this, by §2. With exponentially small exception, both truncated evolutions have the same increments as their respective half-lines throughout the left half up to $T$. On that exception the positive deficit in (7) is at most $\phi(r,k)T$, since increments are nonnegative. This proves (7) without a bound on the sup distance over infinitely many sites. Finally for $r>a_k$ compare heights from the same deterministic start to the process with fewer attempts at $a_k$. Every increment can only increase, and the reference flux stays $1/4$ by (3).

## 6. Two boundaries

All estimates below are with fixed parameters as $N$ tends to infinity. On a half-line whose initial occupancies are at least $j$, subtracting the same integer $j$ everywhere gives the process of capacity $c-j$ with unchanged height increments. Indeed this adds $ji$ to the height at cut $i$, preserving the bulk test and shifting the input threshold accordingly. The smaller process maintains nonnegative occupancies. We apply this operation on the half-line only. An actual finite exit could drain below the baseline.

**Upper bounds.** Start the finite chain at constant occupancy $j\in\{0,\ldots,c\}$. On the left half, by localization its increments agree except on an exponentially unlikely event with those of the half-line started at that constant. Subtracting the baseline gives an empty process of capacity $c-j$. On the reflected half the constant hole occupancy is $c-j$, giving an empty process of capacity $j$. Thus on the good event the maximum increment is at most the maximum of the two half-line accepted counts. Both divided by $T$ converge in $L^1$ to their corresponding reference fluxes by (4), regardless of dependence. On the bad event the finite maximum is at most the sum of all finite clock counts, which has second moment $O(N^4)$. Cauchy-Schwarz makes this event's contribution $o(T)$. By (2),
$$
\limsup_N J_N\le
\min_{0\le j\le c}\max\{\phi(\alpha,c-j),\phi(\beta,j)\}.
\tag{8}
$$

**Lower bounds.** For each $1\le\ell\le c$ start the interval with occupancies alternating between $\ell-1$ and $\ell$. The half-line for the left half has baseline $\ell-1$, residual capacity $c-\ell+1$ and an alternating binary start. The reflected holes have baseline $c-\ell$, residual capacity $\ell$ and one of the two alternating starts. Couple the two comparisons with the finite process on their respective prefixes as in §2. Each may use fresh clocks beyond its prefix, with the shared interior clocks through cut $N-1$ in its own orientation. No independence between comparisons is needed. The two halves cover all cuts. By (7) the expected positive deficit of the minimum from $T$ times the smaller reference current is $o(N)$, bounded by the sum of the two deficits plus $O(T)$ times the probability of a failed localization. Hence (2) gives
$$
\liminf_N J_N\ge
\max_{1\le\ell\le c}\min\{\phi(\alpha,c-\ell+1),\phi(\beta,\ell)\}.
\tag{9}
$$

**Matching the lists.** Write $a_j'=\phi(\alpha,c-j)$ and $b_j=\phi(\beta,j)$. These lists are respectively nonincreasing and nondecreasing, with $a_c'=b_0=0$. Let $t$ be the right side of (9). For any $\ell,j$, either $j\le\ell-1$ or $j\ge\ell$, so $\min(a_{\ell-1}',b_\ell)\le\max(a_j',b_j)$. Conversely, choose the first $j$ with $a_j'\le t$. If $j>0$, $a_{j-1}'>t$ forces $b_j\le t$ by the definition of $t$. For $j=0$ the latter holds automatically. Thus (8) and (9) coincide, proving (1) without a strict crossing assumption.

The accompanying finite checks exercise the comparisons separately. They do not assert (1) at finite length.
