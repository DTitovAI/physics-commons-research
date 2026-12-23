# A shrinking error band for activated random walk on cubes

## 1. Result and priority

Consider nearest-neighbour symmetric activated random walk, killed on leaving a finite set in $\mathbb{Z}^d$, $d\ge2$. Write $p=\lambda/(1+\lambda)\in(0,1)$ for the sleep probability at an isolated update, $\rho=\zeta_c(d,\lambda)$ for the infinite-volume all-active Poisson fixation threshold, $S_U$ for wired stationary mass, and $M_U(j)$ for the mass after $j$ independent uniform drives from empty, stabilizing after each. Put
$$
 Q_L=\{1,\ldots,L\}^d,\quad N=L^d,\quad
 e_L=(\log L)^{-1/(3d+6)}\quad (L\ge3).
$$

**Theorem.** For every $0<a<1$, there are $C,L_0$ depending only on $d,a$ such that for $L\ge L_0$,
$$
 \Pr\{|S_{Q_L}/N-\rho|>Ce_L\}\le e^{-L^{d-a}},
 \qquad
 \Pr\left\{\max_{0\le j\le\lfloor\exp(L^{d-a})\rfloor}
 |M_{Q_L}(j)/N-\min(j/N,\rho)|>Ce_L\right\}
 \le e^{-L^{d-a}}. \tag{1}
$$
The stationary assertion also holds on lattice balls of radius $L$, using their own volume. In particular the mean absolute density error is $O_d(e_L)$, including at the bend. The constants are uniform over the sleep parameter. This proves the requested convergence with an explicit, nonoptimal rate. It does not determine the fluctuation scale.

**Prior work.** The unquantified cube limits are already stated in Y. Shmalo [S1, Theorem 1 and Corollary 11]. His [S2, Theorem 1] gives volume exponents at *fixed* tolerances under the cube limit. The rate question appears after [S1, Corollary 11]. We build on his potential grids, transfer counting, trace collars and local activity argument. The new steps are a growing-scale estimate with an explicit entropy budget, a two-sided finite-size location argument, and a quantitative truncated-potential test for the driven mass. The proof below supplies the needed comparisons so no asymptotic density hypothesis or unspecified rate from those preprints is used. Related Commons work [C] on the square treats a subunit upper barrier and lower bounds. We do not use its torus comparison.

## 2. Finite facts and the two infinite inputs

Write $P$ for the within-set transition matrix, $G=(I-P)^{-1}$. For absorbing trace chains below these symbols refer to their own kernels. All sinks are omitted. At site $x$ take iid arrows of law $P(x,\cdot)$ with the missing mass going to the sink. Before each arrow let an independent bit of probability $p$ indicate whether there is at least one sleep attempt after the preceding jump and before this arrow. Indeed consecutive sleep attempts before a jump have geometric count. If the total input at a site is $j\ge1$, the first $j-1$ departures are eventually forced and the last particle stays precisely for bit $\xi_x(j)=1$. Set $\xi_x(0)=0$.

For all-active counts $b$, write $I_x(u)$ for the number of arrows to $x$ in the first $u_y$ arrows at each $y$. The jump counts are the least fixed point
$$
 u_x=b_x+I_x(u)-\xi_x(b_x+I_x(u)),\qquad s=b+I(u)-u .
$$
The response $j-\xi_x(j)$ is nondecreasing. Batching arrivals and iterating from zero gives the least solution. A legal sequence cannot exceed any solution by the first excess departure test. Routing every particle all the way to exit without sleep bounds the jumps and has finite mean. These are the usual abelian comparisons [R, §2], [S1, §2]. In particular the chain from empty can be run as one batch. A subregion can be replayed by giving it all realized outside arrivals in advance, killing on exit. Its true jumps solve those equations and the actual internal sequence with arrivals advanced is legal, giving equality by minimality. This is a pathwise assertion. Those arrival counts need not be independent of the stacks.

One active per site gives the stationary law [LL]. Extras can first be legally routed to exit with company, leaving fresh instructions. This proves invariance under any additions, and empty is accessible from any stable state under uniform drive by prescribed jumps. For arbitrary deterministic active inputs the retained count is increasing in stochastic order under addition [F, Lemma 7]. Force only the extras out by acceptable topplings ignoring their sleeps, then stabilize the original counts on fresh stacks. Least action bounds the legal exits by these exits, since exits increase with jump counts. This argument works in all dimensions. Conversely legally routing excess over one until all counts are at most one and then using this order gives stationary domination for the **total**. Increasing sleep bits decreases jumps by iteration and therefore increases the total retained.

For i.i.d. Poisson input of mean $q<\rho$, expected exits in growing cubes are $o(N)$ by [RT, Proposition 10]. Consequently
$$
 \Pr(S_{Q_L}/N <\rho-r)\longrightarrow0\qquad(r>0) . \tag{2}
$$
Use any $q\in(\max(0,\rho-r),\rho)$ and stationary domination, with trivial cases understood. For $q>\rho$, the jump count at any fixed site in increasing killed boxes tends almost surely to infinity by [R, Theorems 2.7 and 2.13] and monotonicity. Every infinite instruction stack has infinitely many jumps almost surely. Only these qualitative infinite-volume facts are used, always with $q,p$ fixed before any infinite-volume passage. We have $\rho\le1$ by the exit criterion. Strict positivity follows from [R, Theorem 7.1] and the strict upper bound from [AFG, Theorem 1.1].

## 3. A shrinking interval with an initially unknown center

Here and below $c,C$ may change, depending on dimension unless stated. We sharpen the estimates in [S1, §3]. Set $n=L+1$, $\eta=e_L$. For some deterministic $m_L\in[0,1]$ we prove
$$
 \Pr(|S_{Q_L}/N-m_L|>C\eta)\le\exp(-L^{1/16}). \tag{3}
$$

**Potential.** With one initial active per site,
$\|u-G(1-s)\|_\infty\le n^{2-1/4}$
except with probability $2N\exp(-c n^{1/2})$. Indeed, for any prefix with jump counts $v$ and current mass vector $b'$,
$v=G(1-b')+G(I(v)-Pv)$ by symmetry. Stop at stabilization or the first count $\lceil2dn^2\rceil$. At fixed $x$ the last term is a martingale sum of $f(z)-Pf(y)$ for jumps $y\to z$, with $f=G(x,\cdot)$ zero off the cube. Reveal the departure before the direction. The sum over $y$ of squared neighbour ranges is bounded by $C\langle f,(I-P)f\rangle=C G(x,x)\le Cn$ by the edge energy identity and projection to one coordinate. The projected walk is lazy with move probability $1/d$, giving diagonal $2d i(n-i)/n$ at coordinate $i$. Thus the predictable squared ranges sum to at most $Cn^3$. Conditional Hoeffding and a union bound give the stated error. Since $G1\le dn^2$ by the same projection, the cap cannot be reached on the good event.

**Bracketing a cell.** Use all dyadic $n^{1/16}\le M\le n^{1/10}$, lines at $\lfloor in/M\rfloor$, $0\le i\le M$, and open lattice cells $B$ between them, $\ell=n/M$. At every exterior neighbour prescribe counts $k_y$ of first arrows, zero outside the host. Add their imports into $B$ to one active per site, then stabilize within $B$. Use the same stacks for all prescriptions. Denote bits and jumps by $s(k),u(k)$.

For deterministic nonnegative brackets $k^-\le k^+$ of width at most $\delta\ell^2$ per neighbour, let $E_B$ be the supremum over intermediate integer prescriptions of the absolute difference in mass from the lower prescription, divided by $|B|$. Then
$$
 \mathbb{E} E_B \le C(\theta+\delta/\theta+\sqrt\delta)
 \quad(0<\theta<1/8,\ \theta\ell\ge 10). \tag{4}
$$
Indeed each fixed prescription has stationary bit law, by independence of the exterior arrows. Taking expected balances shows that $g=\mathbb{E}(u(k^+)-u(k^-))$ is harmonic with exterior values $k^+-k^-$, hence $0\le g\le\delta\ell^2$. The expected incoming counts use the mean of each direction at its exposure, with integrable numbers of jumps. All intermediate counts are bracketed pointwise by monotonicity.

Take a product of smooth one-dimensional cutoffs $f\in[0,1]$, zero up to distance $\theta\ell/2$ from the faces, one from distance $\theta\ell$ inward in each coordinate, extended by zero. Its differences and discrete Laplacian are bounded by $C/(\theta\ell)$ and $C/(\theta\ell)^2$, respectively, and supported on at most $C\theta|B|$ sites. The weighted mass difference is a sum of $f(z)-f(x)$ over the extra arrows from each $x$ to $z$, since the input differences carry zero weight. The absolute drift costs at most $C\delta/\theta^2$ in expectation at each layer site. For the centered part first stabilize the lower input and then add the excess of the upper one. At $x$ the sum of $f(z)-P_B f(x)$ over the extra arrows is a martingale in the legal exposure, with expected quadratic variation at most $C\delta/\theta^2$. Its expected absolute maximum is at most $C\sqrt\delta/\theta$ by the second moment inequality, first truncating the horizon. Every intermediate prefix is covered by this maximum. Summing only on the layer and removing the weights gives (4). Take $\theta=c_1\eta,\ \delta=c_2\eta^2$ with successive small constants so the bound is at most $\eta$.

**An explicit entropy calculation.** For arrays on the lattice including the exterior lines, write
$$
 D_M(h)^2=M^{-d}\sum_B\max_{y\in\overline B}|h(y)|^2.
$$
For each $M$ there is a deterministic list of at most $\exp(o(\eta^2 M^d))$ arrays, zero on the exterior faces. For every $0\le b\le1$, all but $o(\log n)$ scales admit a list member approximating $n^{-2}Gb$ to $D_M$ error $\alpha/M^2$ where $\alpha=\delta\sqrt\eta/32$. Here the number of exceptional scales is uniform in $b$.

To prove it, use the sine basis $e_k=2^{d/2}\prod_i\sin(\pi k_i x_i/n)$, $1\le k_i<n$, orthonormal with weight $n^{-d}$. Write $r_k=\max_i k_i$. The eigenvalues $\lambda_k$ of $I-P$ obey $n^2\lambda_k\asymp r_k^2$. Hence the coefficients $a_k$ of the potential have $\sum r_k^4 a_k^2\le C$. We use
$$
 D_M\Big(\sum z_k e_k\Big)^2\le C\sum (1+r_k/M)^{2d}|z_k|^2.
$$
On rescaling to the unit cube, apply $\sup_I |g|^2\le 2|I|^{-1}\int_I g^2+2|I|\int_I(g')^2$ in each coordinate, then sum. Intervals have length comparable to $1/M$ and the mixed derivatives are orthogonal across frequencies for each fixed derivative pattern.

Smooth with $\exp[-\beta(n/M)^2(I-P)]$ for $\beta=c_3\alpha$. The maximum error is $\le\beta/M^2$ by integrating the substochastic heat operator on $b$. Retain $r_k\le M/K$ where $K=\lceil\eta^{-3/d}\rceil$. In coefficient distance $\beta/M^2$ an ellipsoid net on axes $C/r_k^2$ has log size bounded by
$$
 C\sum_{r_k\le M/K}\log(C(1+M^2/(\beta r_k^2)))
 \le C(M/K)^d(1+\log(K^2/\beta))=o(\eta^2M^d).
$$
This follows by packing half-radius balls, enlarging each axis by that radius and a constant factor, then grouping frequencies dyadically. The preceding norm bound makes the low-mode error $\le C\beta/M^2$.

For the discarded smoothed tail $T_M$, summation over dyadic scales gives
$$
 \sum_M M^4 D_M(T_M)^2
 \le C\sum_k r_k^4 a_k^2
 \sum_{M<K r_k} (M/r_k)^4(1+r_k/M)^{2d}
                 e^{-c\beta(r_k/M)^2}
 \le C\big(K^4+|\log\beta|+\beta^{-(d-2)}\big).
$$
Split $M/r_k$ at $1$ and $\sqrt\beta$ to see the last bound, with a logarithm in dimension two. After division by $\alpha^2$, this is
$O(\eta^{-5}(\eta^{-12/d}+|\log\eta|+\eta^{-5(d-2)/2}))=o(\log n)$
since $5+\max(12/d,5(d-2)/2)<3d+6$. Choose $c_3$ small. This proves the list assertion.

**Using the lists.** Bracket the counts on internal grid lines by rounding $n^2h\pm\delta\ell^2/4$ outward and clipping below at zero, for each list array $h$. The width is at most $\delta\ell^2$. Cell averages of the lower mass density have deterministic means $\mu_B=\mathbb{E} S_B/|B|$. Within any parity class of cell indices the variables and discrepancies use disjoint stacks. Thus by Hoeffding, outside probability $C\exp(-c\eta^2 M^d)$ the average of lower densities differs from the average of $\mu_B$ by at most $\eta$ and the average of discrepancies is at most $2\eta$. This holds simultaneously over lists and scales except with probability at most $\exp(-2L^{1/16})$ for large $L$, since $d\ge2$.

Apply the lists to $b=1-s$. On the potential event $n^{2-1/4}=o(\delta\ell^2)$ uniformly. At a good scale the true counts are bracketed except on a fraction at most $(8\alpha/\delta)^2\le\eta$ of cells. Replay, and account for the omitted lines and unequal volumes at cost $O(1/\ell)$. Thus $S_{Q_L}/N$ lies within $C\eta$ of $M^{-d}\sum_B\mu_B$ on more than half the scales. Their deterministic median serves as $m_L$. This proves (3).

## 4. A finite-size test locating the interval

We give the counting details of the transfer from [S1, §§4–5] because the comparison cost must be paid at a shrinking collar fraction. The test below uses both ends of (3).

**Counting.** In a finite absorbing network with arrow matrix $Q$ put $\Delta_J=\det(I-Q_{JJ})$. The probability of no cycle among one arrow per vertex of $J$, staying in $J$ along the cycle, is $\Delta_J$ by inclusion-exclusion. For a signed integer source $b$,
$$
 \sum_{v\ge0}\Pr(v=b+I(v))\le 1/\Delta_V, \tag{5}
$$
where $V$ is the network. Indeed route residual positive units until killed or canceled against negative units. A positive residual forces the next arrow in any balance, so deleting that arrow is a bijection to the updated balances. At termination a nonzero nonpositive residual admits none by summation. Otherwise the mean count is that for zero on fresh stacks, say $H$. All nonnegative sources thus give $H$. For source one everywhere, the forced routing to exit gives the unique balance with acyclic last arrows. Along its internal last arrows departure times strictly increase. Any extra balanced arrows would stay in their nonempty support and give a last-arrow cycle. Delete one last arrow per site. For a prescribed acyclic family $e$, the residual source is the nonnegative vector of its internal arrivals. At fixed residual lengths the deleted arrows are independent of the prefixes. Summing nonnegative weights gives $1=\Delta_V H$, proving (5).

Partition into blocks. For stationary bits and any event $E$,
$$
 \Pr_{\pi_V}(E)\le \frac{\prod_B\Delta_B}{\Delta_V}
       \Pr_{\otimes_B\pi_B}(E). \tag{6}
$$
Here each separate block kills on exit. To see this, sample with two actives per site. Sum over guesses of the incoming cross-block vector $k$, retaining only consistency with exports. In each block first route excess over one out of the block, yielding one active per site. Then stabilize with fresh stacks. Fix the second-stage outputs and their cross-block arrivals $h$. The first-stage counts $v$ must obey
$$
 k=h+I_{\rm cross}(v),\qquad v=2\mathbf{1}-\mathbf{1}+h+I(v).
$$
Thus given $h$ each prefix determines its guess. A deterministic routing order avoids a multiplicity of transcripts. The last first-stage arrows exist everywhere and are acyclic within each block. Every sender keeps one, so a later arrival forces a later departure. Deleting these arrows and using (5) on the residual source gives at most $\prod_B\Delta_B/\Delta_V$ after summing the deleted families. The second-stage probabilities sum over $h$ to the product law. No actual imports have been conditioned on.

For arbitrary active input declare a block good if every site sends a first-stage arrow. For a specified group of good blocks the same bound for events on those blocks holds with their determinants only in the numerator and a factor $2^{|D|}$ for the remaining vertices $D$. Indeed the residual vector $T$ after stage one equals one on good blocks and has at most $2^{|D|}$ choices elsewhere. The equation becomes $v=b-T+h+I(v)$. Delete last arrows only on good blocks. The residual source may be signed, exactly the reason for (5). A designated routing block with no sleep and at least one initial particle per site can instead be emptied in stage one. It contributes its determinant, $T=0$ there, and no second-stage output, since its last internal arrows are acyclic too.

**Separated cores.** Tile by side $H=L+1$, taking the lower side-$L$ cell in each complete tile. Let $C$ be the union of concentric side-$L-2w$ cores, $W$ the removed collars, and $\Gamma$ the rest of the host $U$. Use $1\le w<L/2$. Trace the killed walk through $W$ on $V=C\cup\Gamma$, with matrix
$Q=P_{VV}+P_{VW}(I-P_{WW})^{-1}P_{WV}$.
Use each core and all of $\Gamma$ as blocks. A path leaving a cell must hit the grid or die before reaching another core. Thus each killed core uses the trace within its isolated cell. Let $Y$ denote its stationary mass, $Z$ the stationary mass on $V$, and $v_L=L^d-(L-2w)^d$. Then
$$
 Y\le_{\rm st}S_{Q_L}\le_{\rm st}Y+v_L,\qquad
 Z\le_{\rm st}S_U\le_{\rm st}Z+|W|. \tag{7}
$$
Set all collar bits to zero or to one. Zero sends initial collar particles to a retained vertex or out, with extras on retained vertices routed away with company. One reserves one particle per collar site and routes all excess onward. Revealing skipped excursions as needed gives independent trace arrows in both cases. This proves (7) by monotonicity.

The factor in (6) for the trace has log at most $C |U|w^{-d}$. Indeed, writing $D_J=\det(I-P_{JJ})$, block elimination gives the ratio
$D_{\Gamma\cup W}D_{C\cup W}/(D_U D_W)$.
In $-\log D_J=\sum_{l\ge1}\operatorname{tr}(P_{JJ}^l)/l$ this retains only loops visiting both the grid and cores. Such a loop moves at least $w/2$ from its root. A free return in $2l$ steps with this displacement has probability at most $Cl^{-d/2}\exp(-cw^2/l)$ by splitting the loop into halves, reversing the second, using the maximal bounded-increment estimate on the half reaching that distance and the free point bound on the other. The point bound follows from Fourier inversion of $(d^{-1}\sum\cos\theta_i)^l$ about the two points of absolute value one. Odd returns vanish. Sum with weight $1/(2l)$ by dyadic ranges about $w^2$.

**Two tests.** Fix large $L$, take $w=\lfloor\eta L/(8d)\rfloor$, and tile $U=Q_{mH-1}$ by $k=m^d$ cells separated by the grid of coordinate multiples of $H$. Edge cells use the outside as the final grid line. Thus $|\Gamma|\le k g_L$ with $g_L=H^d-L^d$. The log cost is at most $C\eta^{-d} k$. By (3),(7), except with probability $\le 2\exp(-L^{1/16})$ a single isolated $Y/L^d$ is within $C_0\eta$ of $m_L$ for a dimension-only $C_0$. Under the product law, at least $\eta k$ exceptions cost at most
$2^k(2\exp(-L^{1/16}))^{\eta k}$.
This absorbs the log cost, with room to spare.

First use (6),(7) on stationary $U$. With probability tending to one as $m\to\infty$, $S_U/|U|\le m_L+C_1\eta$, since the collars, exceptional cells and grid each cost $O(\eta)$ in density. By (2) this forces $\rho\le m_L+C_1\eta$.

For the reverse test start from i.i.d. Poisson of fixed mean $q\in(\rho,2)$ plus one extra at every grid site. Suppress sleep on grid and collars. This increases jump counts relative to unmodified input. Route initial collar particles first, then use the trace, retaining no sleep on the grid. Conditional on this initial routing the trace stacks are fresh.

The proportion of cores failing the good-block condition for the *actual replay* tends to zero in probability as $m\to\infty$. Here $L,w$ are fixed. At a grid point next to a cell deep in $U$ the count diverges in probability by comparison with the unmodified process on a growing centered cube. Each departure there initiates one trace step. A straight path through the collar to the core has positive probability, so arbitrarily many arrivals reach the core in probability. To avoid conditioning, first consider a fixed large prefix of iid trace arrows and subtract the probability that fewer arrows were used. In the core, routing excess from arbitrarily many such imports forces arbitrarily many departures throughout the fixed connected core, by the same prefix argument along paths, as at most one stays per site. This argument concerns the first phase with **all actual imports batched**. Grid points on an exterior face can be omitted with a vanishing fraction of cells. Average these bounds and use Markov's inequality.

Apply the good-block version of (6) with the emptied grid, summing over up to $\delta k$ omitted cores. The extra cost is at most $2^k(2^{L^d}/\Delta_*)^{\delta k}$, where $\Delta_*>0$ is the common isolated core determinant. Choose $0<\delta<\eta$ small enough at this fixed $L$ to make the second factor at most $e^k$. The independent core estimate above still absorbs all costs, uniformly in the initial trace input. With probability tending to one at least $(1-\delta-\eta)k$ cores retain at least $(m_L-C_0\eta)L^d$ particles each. The original available mass is at most $k(qH^d+g_L+o(1))$ in probability. Thus $m_L\le q+C_2\eta$. Send $q\downarrow\rho$ **after** $m\to\infty$. Together the tests give
$$
 |m_L-\rho|\le C\eta. \tag{8}
$$
No quantitative infinite-volume fixation or activity estimate was used. In particular no size threshold depending on $p$ from those qualitative facts enters (8).

**Amplification.** On a host cube or ball of size parameter $L$ tile instead at cell side $l=\lfloor L^{a/(2d)}\rfloor$ and width $\lfloor e_l l/(8d)\rfloor$. The uncovered grid and incomplete tiles occupy a fraction $O(1/l+l/L)$. The number of full cells is comparable to $L^{d-a/2}$. Repeat the first test in both tails with (8) at side $l$. The probability of either error exceeding $C e_l=O_{d,a}(e_L)$ is at most twice the exponential of minus the cell count, giving the stationary part of (1).

## 5. Driven lower bound without a compactness step

Take $0\le j\le\rho N$ and $t=j/N$. Write $s,u$ for the final bits and jump counts, $\eta=e_L$, $w=G(t\mathbf{1}-s)$, $H=\eta^2 L^2$. We prove
$$
 \sum_x(t-s_x)\le C\eta N \tag{9}
$$
outside an event of probability at most $\exp(-L^{d-a/2})$ for all sufficiently large $L$. The upper bound on retained mass at these times is deterministic.

**Two probabilistic estimates.** First,
$$
 \|u-w\|_1\le \eta^5 N L^2 \tag{10}
$$
except with probability $C\exp(-c\eta^{10}N)$. As in [S2, §3], assign an independent walk to each label continuing up to exit, and subtract unused tails beginning at surviving positions. The full and unused occupation sums have difference $u$, with respective means $tG\mathbf{1}$ and, conditionally on stabilization history, $Gs$. Each sum uses at most $N$ independent walks in its own probability calculation. A walk hitting $x$ has geometric local time there of mean $G(x,x)\le CL$ counting the hit. Thus for either sum the variance at $x$ is at most $CL$ times the mean, the sum of means is at most $CNL^2$, and the expected centered $\ell^1$ norm is at most $CNL^{3/2}$. For this norm reveal one independent walk at a time. Each martingale difference is bounded in absolute value by the walk lifetime plus its mean by independent replacement. Lifetimes divided by $L^2$ have uniform exponential tails by the mean bound and iteration of Markov's inequality. Thus the conditional mgf of each centered difference divided by $L^2$ is at most $\exp(C\theta^2)$ for $|\theta|\le c$ by Taylor expansion. Exponential Markov gives (10) separately on the two sums. It also gives a cap $CNL^2$ on total jumps except with probability $e^{-cN}$. We use only a union bound between the two calculations.

Second, tile by disjoint full cubes $B$ of side $\ell=\lfloor\sqrt L\rfloor$, discarding the boundary remainder. Except on a fraction $\eta$ of the cells, we have
$$
 \#\{x\in B:u_x\ge H/2\}\ge(1-\eta)|B|
 \quad\Longrightarrow\quad
 \sum_{x\in B} s_x\ge(\rho-C\eta)|B|. \tag{11}
$$
Here $\sum_{x\in B}$ in (11) sums over sites of that cell. To see this, condition only on the batched input locations and use the site stacks. On the jump cap there are at most $\exp(C\ell^{d-1}\log L)$ possible import vectors per cell. For each fixed vector first route excess above one, then stabilize as in [S2, Lemma 9]. If the routing leaves at most $2\eta|B|$ holes, add one active at each hole after the stabilization. By batching on fresh stacks the augmented output has stationary mass law conditional on the first phase. Additions increase mass by at most their number, so the stationary bound with parameter $a/2$ at scale $\ell$ gives (11) up to failure probability $\exp(-\ell^{d-a/2})$, since $e_\ell=O(\eta)$. Otherwise, no hole has sent a first-stage arrow. The premise forces at least $\eta |B|H/2$ jumps in the second stage, from at most $|B|$ particles. This exceeds any fixed multiple of $|B|\ell^2$ for large $L$, so the lifetime estimate bounds the probability by $\exp(-c|B|)$.

Union over import vectors inside each cell. The event that any such trial violates (11) depends only on its cell stacks for the fixed input. These events are independent across cells. The cap itself was **not** conditioned upon. Thus if there are $k$ full cells, the probability of more than $\eta k$ failures and the cap holding is at most
$2^k\exp(-c\eta k\ell^{d-a/2})$.
The exponent in magnitude dominates $L^{d-a/2}$ since $k\ell^d\asymp N$. The label and stack constructions used for (10) and (11) have the same joint law of $s,u$ by independent instructions at each legal move.

**A signed truncation.** Set $A=I-P$. For every $r\in[H,2H]$, concavity of $z\mapsto\min(z,r)$, with zero sink value, gives
$$
 A\min(w,r)\ \ge\ \mathbf{1}_{\{w<r\}}Aw.
$$
Let $\psi$ be the product of coordinate cutoffs $\min(1,i/b,(L+1-i)/b)$ with $b=\lfloor\eta L\rfloor$. They are concave on each coordinate line and vanish on the exterior faces. Thus $A\psi\ge0$, $\sum(1-\psi)\le C\eta N$ and $\sum A\psi\le C L^{d-1}/b$ by summing the boundary flux. Symmetry gives
$$
 \sum_{w_x<r}(t-s_x)\le C\eta N+\langle A\psi,\min(w,r)\rangle
 \le C\eta N + 2H C L^{d-1}/b\le C'\eta N. \tag{12}
$$
The sign of $w$ itself was unrestricted.

For the complement choose $r$ by averaging uniformly over $[H,2H]$. Replace $w$ inside each full cell by its average $\bar w_B$. Energy and the cell Poincaré bound give
$$
 \sum_B\sum_{x\in B}|w_x-\bar w_B|
 \le C\ell \sqrt{N\langle w,Aw\rangle}\le C \ell N L.
$$
Indeed the squared cell estimate follows by writing pairwise differences along coordinate paths, applying Cauchy–Schwarz and averaging endpoints. The last inequality uses $|Aw|\le1$ and $\|w\|_\infty\le C L^2$. Consequently some $r$ changes at most $C\ell NL/H=o(\eta^2 N)$ memberships of the upper set in this replacement. On (10), at most $2\eta^3N$ sites with $w_x\ge r$ have $u_x<H/2$. Hence in the union of cells selected by $\bar w_B\ge r$, all but $O(\eta N)$ sites lie in cells meeting the premise of (11) and satisfying its conclusion. Indeed each failing premise costs more than $\eta |B|$ discrepancies. In those good cells the average deficit $t-s$ is at most $C\eta$ since $t\le\rho$. The exceptional cells, changed memberships and discarded boundary remainder cost $O(\eta N)$. Add (12) to obtain (9).

For larger $j$ compare by stochastic mass monotonicity to $\lfloor\rho N\rfloor$ from below and to stationarity from above, conditional on the batched locations when comparing inputs. The floor costs at most one particle. The individual error probabilities with exponent $d-a/2$ allow a union bound through $\lfloor\exp(L^{d-a})\rfloor$ drives without any independence in time. This proves (1).

## Sources

- [S1] Y. Shmalo, [The density and hockey-stick limits for activated random walk on lattice cubes](https://doi.org/10.5281/zenodo.25160335), v2, §§2–5, particularly Lemmas 4–8 and 10 and the proof of Theorem 9.
- [S2] Y. Shmalo, [Density, aggregate shape and relaxation for activated random walk](https://doi.org/10.5281/zenodo.25160414), v2, §§2–4.
- [C] [Physics Commons issue 4070, PC-643](https://github.com/OpenRSI-Foundation/physics-commons/issues/4070) and [its proof](https://github.com/H-Freax/physics-commons-submissions/blob/a3c11128440735366c32a40c3dab211ce12f81a0/PC-643/submission/solution.md).
- [F] N. Forien, [A new proof of superadditivity and of the density conjecture for Activated Random Walks on the line](https://arxiv.org/abs/2502.02579), §§2, 5–6.
- [LL] L. Levine and F. Liang, [Exact sampling and fast mixing of Activated Random Walk](https://arxiv.org/abs/2110.14008), Theorem 1.
- [R] L. T. Rolla, [Activated Random Walks on Zᵈ](https://arxiv.org/abs/1906.05037), §2, especially Theorems 2.7, 2.13.
- [RT] L. T. Rolla and L. Tournier, [Non-fixation for biased activated random walks](https://arxiv.org/abs/1507.04732), Proposition 10, the amenable-graph criterion.
- [AFG] A. Asselah, N. Forien and A. Gaudillière, [The critical density for activated random walks is always less than 1](https://arxiv.org/abs/2210.04779), Theorem 1.1.
