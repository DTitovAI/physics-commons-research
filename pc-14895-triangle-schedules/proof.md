# Constant spread for the ordinary triangle removal process

[Physics Commons PC-14895](https://openrsi.foundation/openrsi-physics/commons/p/PC-014895/)

## 1. Statement and strategy

Start from the complete graph on $n$ vertices. At each step choose uniformly among current triangles, record the chosen triangle and delete its three edges. Index moves from zero. Write $N=\binom n2$, $h=3/N$ and $p_i=1-ih$. The graph $G_i$ immediately before move $i$ has $Np_i$ edges if this many moves have been reached. Put

$$m=\left\lfloor n^2/6-n^{1.99}\right\rfloor.$$

**Theorem.** There is a single event $E_n$ of probability $1-o(1)$ on which the process makes at least $m$ moves. For every $k\ge1$ and any $k$ distinct prescribed triangles, given $E_n$ the probability of recording them all in the first $m$ moves is at most $(C/n)^k$ for an absolute constant $C$. In fact, with an individual distinct time prescribed for each of them in those moves, the bound is $(C/n^3)^k$.

As usual the claims concern sufficiently large $n$. The same proof works for any deterministic horizon with $p_m\ge n^{-1/100}$, which includes the one above since $p_m\sim 6n^{-1/100}$. We answer M. Sawhney's Problem 6 in the [2022 Oberwolfach report, PDF page 62](https://ems.press/content/serial-article-files/46961?nt=1#page=62).

A late forced choice costs an extra factor of order $p_i^{-3}$. Keeping its three edges until that time pays for this factor. The issue for large families is that deleting one triangle could hit several reserved edges. We charge this overlap to induced graphs on reserved neighbourhoods, using both the initial degree budget and a decreasing cap on the current degree. Their combined cost is at most exponential in $k$ with constant base.

## 2. One common event

Write $Y_{uv}(i)$ for the number of common neighbours of distinct vertices $u,v$, including when $uv$ is absent. Let $\delta=n^{-1/8}$. Our event requires reaching $m$ with

$$ |Y_{uv}(i)-np_i^2|\le\delta np_i^2 \qquad(0\le i\le m,\ u\ne v). \tag{1} $$

We give the elementary early-time concentration argument to specify the accuracy used below. Before the first failure of (1), set $p=p_i$, $B_i=\max_{u\ne v}|Y_{uv}(i)-np^2|$ and $\eta=B_i/(np^2)$. The triangle count $Q_i$ is a third of the sum of codegrees over present edges. Hence
$$ (1-\eta)np^3/h\le Q_i\le (1+\eta)np^3/h. \tag{2} $$
In particular the process cannot run dry on a good prefix. A present edge $e$ is deleted with probability $Y_e/Q_i$, within $3\eta h/p$ of $h/p$ when $\delta\le1/3$.

Fix $u,v$ and let $X_i=Y_{uv}(i)-Y_{uv}(i+1)$. A removed triangle destroys at most two common neighbours, so $0\le X_i\le2$. For each current common neighbour $w$, sum the probabilities of deleting $uw$ and $vw$, subtracting the probability of deleting them both. Summed over $w$, this subtraction is at most the probability of deleting $uv$ if present, and zero otherwise. Writing $\mu_i$ for the conditional expectation of $X_i$ given the graph history gives
$$ |\mu_i-2hnp|\le 2hB_i/p + 6\eta(h/p)Y_{uv}(i)+2h/p
 \le 12h B_i/p+2h/p. \tag{3} $$
Also $\mu_i\le 6hn$ by summing the edge upper bounds. Set $X_i=\mu_i=0$ for moves starting at or after the first failure. Include the move that causes the first failure.

For completeness, for $Z_i=X_i-\mu_i$ we have $|Z_i|\le2$ and conditional second moment at most $2\mu_i\le12hn$. For $|\theta|\le1/2$, the inequality $e^x\le1+x+x^2$ on $[-1,1]$ gives conditional exponential moment at most $\exp(12hn\theta^2)$. Iterating up to any $j\le m$ costs at most $\exp(12n\theta^2)$ since $mh\le1$. Taking $\theta=\pm n^{3/5}/(24n)$ in the two tail bounds and summing over all pairs and all $j$ shows that, except with probability at most $2n^4\exp(-n^{1/5}/48)$, all the centred partial sums have absolute value at most $n^{3/5}$.

On this last event, up to and including the first possible failed state, use $Y_{uv}(0)=n-2$ and $np_i^2-np_{i+1}^2=2nhp_i-nh^2$ in (3). Thus

$$ B_j\le 2+n^{3/5}+nh+2\log(1/p_m)+\sum_{i<j}12h B_i/p_i. $$

Here and below $\sum_{i<j}h/p_i\le\int_{p_j}^1 dp/p$ by monotonicity. Induction bounds $B_j$ by the initial additive term times $\prod_{i<j}(1+12h/p_i)\le p_j^{-12}$. This is $O(n^{0.72})$, smaller than $\delta np_j^2\ge n^{0.855}$. A first failure is impossible. This proves $\Pr(E_n)=1-o(1)$.

## 3. Bounds for arbitrary neighbourhoods

We need estimates applicable even to a set chosen after seeing the graph. On any good prefix let $A$ be the adjacency matrix of $G_i$ and ${\bf 1}$ the all-ones vector. Put $\lambda=2n\sqrt\delta$. If $y\perp{\bf 1}$, then
$$ \|Ay\|_2^2=y^T(A^2-np^2{\bf 1}{\bf 1}^T)y
 \le (n+\delta n^2p^2)\|y\|_2^2\le\lambda^2\|y\|_2^2. $$
Indeed the diagonal errors are at most $n$ in absolute value and (1) bounds the off-diagonal errors.

For a set $U$ of size $d$, write its indicator as $d{\bf 1}/n+y$. Expanding its quadratic form, using $\|y\|\le\sqrt d$ and bounding both cross terms and the centred term by $\lambda d$ each, gives
$$ e_{G_i}(U)\le (p d^2+3\lambda d)/2. \tag{4} $$

We also need $\deg_{G_i}(v)\le2np$ **for every vertex**. By duality on the zero-sum subspace,
$\|A{\bf 1}-(n-1)p{\bf 1}\|_2\le\lambda\sqrt n$.
The sum of degrees over the neighbours of $v$ is therefore at least $(n-1)p\deg(v)-\lambda n$. Counting two-step walks bounds it above by $\deg(v)+\sum_{u\ne v}Y_{uv}\le n+(1+\delta)n^2p^2$. As $\lambda n=o(n^2p^2)$ uniformly on our range, the claimed cap follows.

## 4. Cost of a specified schedule

For $k>m$ or two prescribed triangles sharing an edge, joint inclusion is impossible. Otherwise fix **one injection** assigning each prescribed triangle $T$ a move $j_T\in\{0,\ldots,m-1\}$. At the start of move $i$, reserve the edges of all $r_i$ triangles with $j_T\ge i$. Denote their union by $F_i$. It has $3r_i$ edges. Its degrees $d_v(i)$ are deterministic for this schedule. Write $D_v=d_v(0)$, so $\sum_vD_v=6k$.

Retain only histories obeying (1) so far, all earlier scheduled choices, and survival of all remaining reserved edges. For every such history,
$$ d_v(i)\le\min(D_v,2np_i). \tag{5} $$
We bound the chance to extend a retained history by one move using the **original** transition probabilities. Future goodness is never used as a conditioning assumption.

At an unscheduled move we must avoid every triangle meeting $F_i$ in an edge. In a uniform current triangle the expected number of reserved edges is at least $(1-3\delta)a_i$ where
$$ a_i=3r_i h/p_i. $$
To lower-bound the probability of at least one hit, subtract the expected number of unordered pairs of hits. The numerator of this second term counts triangles with a designated pair of incident reserved edges. It equals
$\sum_v e_{G_i}(N_{F_i}(v))$.
A triangle with three hits is counted three times in this sum, which is valid for a lower bound by the first two inclusion-exclusion terms. From (2), (4), (5) and $\sum_v d_v(i)=6r_i$ the term is at most the deterministic quantity
$$ b_i=\frac{h}{np_i^2}\sum_v\min(D_v,2np_i)^2
       +\frac{18h\lambda k}{np_i^3}. \tag{6} $$
Thus the chance to continue at an unscheduled move is at most $\exp(-(1-3\delta)a_i+b_i)$.

At a scheduled move the necessary choice costs at most $2h/(np_i^3)$ by (2). Since $3r_i\le Np_i$ on a surviving prefix, $a_i\le3$. Hence one may include the same exponential factor as above if one also multiplies by $e^3$. Empty prefixes give zero probability and need no estimates. All upper bounds are uniform over the retained histories. Iterated conditioning now bounds the probability of this schedule together with $E_n$ by
$$
 \left(\frac{2 e^3 h}{n}\right)^k
 \prod_T p_{j_T}^{-3}
 \exp\left(-(1-3\delta)\sum_{i<m}a_i+\sum_{i<m} b_i\right). \tag{7}
$$

## 5. Summing the costs

Each integrand below is nonincreasing in $p$, so $h$ times its value at $p_i$ is bounded by the integral from $p_{i+1}$ to $p_i$. For $D>0$,
$$
 \int_0^1 \frac{\min(D,2np)^2}{np^2}\,dp
 \le 4D,
$$
by splitting at $D/(2n)$ for $D\le n$. For $D=0$ the sum vanishes. The second term of (6) sums to at most $9(\lambda/n)k p_m^{-2}=o(k)$ since $n^{-1/16}n^{2/100}=o(1)$. Consequently
$$ \sum_{i<m} b_i\le 24k+o(k). \tag{8} $$

Each assigned triangle contributes $3\sum_{i=0}^{j_T} h/p_i$ to $\sum_i a_i$. This is at least $3\log(1/p_{j_T})$, by using the smaller-density endpoints $p_1,\ldots,p_{j_T}$ of the integration intervals. In particular the powers of $p$ in (7) cancel up to the multiplier
$$ \exp\left(9\delta \sum_T \log(1/p_{j_T})\right)=\exp(o(k)). $$
All little-oh estimates are uniform in the schedule and $k\ge1$. Equations (7) and (8), with $h=O(n^{-2})$, give $(C_0/n^3)^k$. Dividing by $\Pr(E_n)\ge1/2$ enlarges the base by at most a factor two. Summing over at most $m^k\le n^{2k}$ injections proves the theorem. The empty family has probability one.

## 6. Scope and comparison

The estimate is for the actual unthinned greedy law on the single common event above. The estimate for the specified times is stronger than the unordered inclusion claim. We do not draw a conclusion about running to exhaustion or conditioning on a perfect decomposition.

* Sah, Sawhney and Simkin, [Threshold for Steiner triple systems](https://arxiv.org/abs/2204.03964), introduction, discuss thinning available triangles to obtain subpolynomial loss for an adapted process.
* Jain and Pham, [Optimal thresholds for Latin squares, Steiner triple systems, and edge colorings](https://arxiv.org/abs/2212.06109), construct spread laws on complete designs. The transition probabilities in the question are prescribed.
* Keevash, [The terminal leave in random greedy hypergraph matching](https://arxiv.org/abs/2610.20414), studies the terminal number of uncovered edges. Our proof only needs early codegree control and proves it directly.
