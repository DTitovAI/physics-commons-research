# The order of the extremal median in nearly regular bond percolation

## 1. Statement

Write $q=19/20$, $h=11/10$, $m=hq$. Put
$$
 a=\operatorname{arcosh}h,\qquad b=\operatorname{arcosh}(1/q),\qquad
 \gamma=\frac{a-b}{2a}=0.13586614\ldots .
$$

**Theorem.** On simple undirected graphs of order $n$, spectral radius $\lambda\ge1$ and maximum degree $d\le h\lambda$, use independent bonds with probability $q/\lambda$. The maximum of the lower medians of the largest component satisfies
$$
 \boxed{\displaystyle M(n)\asymp
      (n/\log n)^\gamma\log\log n}\quad(n\longrightarrow\infty).
$$
All implicit constants are absolute. Logarithms are natural.

This concerns [PC-91732](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91732), [proposal 17980](https://github.com/OpenRSI-Foundation/physics-commons/issues/17980). For background see [Christoph, Morawski and Wigderson, Question 5.2](https://arxiv.org/abs/2608.19145) and [Shmalo, Theorems 1.1 and 1.4](https://raw.githubusercontent.com/yspennstate/near-regular-percolation-components/7e523f9bf492c2ad155d8b9f847a5b2f770c6dcf/paper/main.tex). The card quotes lower and upper exponents about 0.00744 and 0.23091. Here a truncated power test fixes the exponent. Excluding immediate reversals costs order $1/d$ in the exponent, and controlling high moments with an average over the starting vertex leaves a logarithm of the degree. For sharpness we use a clique to pin the radius as in the construction on the card, but use two-way expanding layers and a second, smaller clique within the initial layer. We prove the estimates needed below.

## 2. A positive kernel for the upper bound

Assume $d\ge2$ since graphs of smaller degree have components of size at most two. Work on nonisolated vertices for now. Let $A,D$ be adjacency and the diagonal degree matrix. Write $p=q/\lambda$. The sum $N$ of nonbacktracking walk matrices with weights $p^k$, including the trivial walk, equals
$$
 N=(1-p^2)(I-pA+p^2(D-I))^{-1}.
$$
Indeed the first three matrices are $I,A,A^2-D$. For $k\ge3$ the recursion is $A_k=A A_{k-1}-(D-I) A_{k-2}$, by excluding a reversal at the first edge. Convergence follows from entrywise domination by ordinary walks and $p\lambda=q<1$.

Set $H=I+p^2(D-I)$ and $P=H^{-1/2}pAH^{-1/2}$. Then $P$ is symmetric, nonnegative, has row sums at most $m$, entries at most $m/d$, and
$$
 \|P\|_{2\to2}\le\frac{q}{1+p^2(\lambda-1)}
 \le Q=\frac{q}{1+10^{-4}/d}.
$$
For a unit vector $y$ put $t=y^TAy$. The quotient $pt/(y^THy)$ at $t\ge0$ is at most $pt/(1+p^2(t-1))$ by $D\ge A$ in quadratic forms. The last expression increases up to $t=\lambda$. Use nonnegativity, $\sqrt{2}\le\lambda\le d$ for the stated bound. Thus, entrywise,
$$
 0\le N=(1-p^2)H^{-1/2}GH^{-1/2}\le G=(I-P)^{-1}.
$$
Extend $P$ by zeros and $N,G$ by identity blocks on isolates.

Write $a_d=\operatorname{arcosh}(m/Q)$, $b_d=\operatorname{arcosh}(1/Q)$,
$r=2a_d/(a_d-b_d)$ and $\gamma_d=1/r$. Uniformly,
$$
 7.35<r<7.4,\qquad \gamma_d\le\gamma-c/d,\qquad
 Q\cosh((1-2/r)a_d)=1. \tag{1}
$$
Indeed the logarithmic derivative of $b_d/a_d$ in $v=\log(q/Q)$ is $\coth(b_d)/b_d-\coth(a_d)/a_d>0$ uniformly on $0\le v\le\log(1+10^{-4}/2)$. Substitution at the endpoints gives $7.3601<r<7.3647$ (the wider bounds in (1) suffice).

## 3. Endpoint distribution

Use counting measure. We prove that $w=G{\bf1}$ satisfies
$$
 \#\{w>x\}\le C n x^{-r},\qquad \max w\le C U,\qquad
 U=(n/d)^{1/r}. \tag{2}
$$

First $G$ is uniformly bounded on $\ell^s$ when $s$ stays in a compact subinterval of $(r/(r-1),r)$, with uniform distance to the endpoints. Take $u=Gf$, $f\ge0$, $\phi(x)=x^{s-1}$, $z(x)=\sqrt{x\phi(x)}$, $\alpha=|1-2/s|$. The increasing concave function
$$
 F(t)=\cosh(\alpha\operatorname{arcosh} t),\quad t\ge1
$$
lies below its tangent $A_0+B_0t$ at $m/Q$. For $0<\alpha<1$ the derivative at $\cosh v$ is $\alpha\sinh(\alpha v)/\sinh v$ and strictly decreases since $v\coth v$ increases. Thus $0<B_0<1$ and $A_0\ge1-B_0>0$. For $\alpha=0$ use the constant tangent. For positive $x,y$,
$$
 \frac{x\phi(y)+y\phi(x)}{2z(x)z(y)}
 =\cosh\!\left(\log(x/y)-\log(z(x)/z(y))\right)
 =F\!\left(\frac{z(x)^2+z(y)^2}{2z(x)z(y)}\right).
$$
Use the tangent and extend the multiplied inequality to zero. Summing against $P_{ij}/2$ at $x=u_i,y=u_j$ gives
$$
 \langle\phi(u),Pu\rangle\le(A_0 Q+B_0 m)\sum_i z(u_i)^2
 =Q\cosh(\alpha a_d)\|u\|_s^s.
$$
The coefficient is strictly below one by (1). Testing $u-Pu=f$ and using Hölder proves the claim for positive data and hence all data.

At $s=r$ use instead
$$
 \phi(x)=\min(x^{r-1},L^{r-2}x),\quad L>0,\qquad z(x)=\sqrt{x\phi(x)}.
$$
The logarithmic slope of $z$ lies between 1 and $r/2$. Thus the first cosh above is at most the displayed $F$ at $\alpha=1-2/r$. The tangent estimate still holds, now with coefficient one. Moreover if $\max(x,y)\ge C_0 L$, the deficit
$$
 2A_0 z(x)z(y)+B_0(z(x)^2+z(y)^2)-x\phi(y)-y\phi(x)
$$
is at least $c_0(z(x)^2+z(y)^2)$. If both arguments exceed or equal $L$, the first cosh equals 1, while $(A_0+B_0t-1)/t$ has a strictly positive infimum on $t\ge1$ by strict concavity and $m/Q>1$. Otherwise the ratio of larger to smaller $z$ is at least $C_0$, so use $F(t)/t\to0$. All constants are uniform by compactness of the range of $Q$.

Apply this to $w$. Besides the edge deficit, the row-sum estimate leaves the slack $B_0\sum_i(m-\sum_jP_{ij})z(w_i)^2$. Combining both, including rows of sum zero, gives
$$
 c L^{r-2}\sum_{w_i\ge C_0 L}w_i^2
 \le\langle \phi(w),w-Pw\rangle
 =\sum_i\phi(w_i)\le\sum_i w_i^{r-1}\le Cn.
$$
Here $s=r-1$ is interior. This proves the distribution bound. Since entries in each row are at most $m/d$ and sum to at most $m$, $Pw$ is bounded by $m/d$ times the sum of the $d$ largest entries of $w$. They are bounded in decreasing order by $C(n/j)^{1/r}$. Now use $w={\bf1}+Pw$ for (2).

## 4. Why the extreme-value factor is only logarithmic in the degree

Explore a cluster from a fixed root. Dominate it by the family tree in which each node tries independently all neighbors of its type except its immediate parent type, with success probability $p$. Ignoring repeated labels couples this to a graph exploration since edges to undiscovered vertices have not yet been tested. Write $T$ for total progeny.

Define pointwise nonnegative vectors
$$
 f_1=w,\qquad f_k=G\sum_{i=1}^{k-1}f_i f_{k-i}\quad(k\ge2).
$$
Then $\mathbb E_v T^k/k!\le f_k(v)$. To see this, first stop at finite depth. The generating series $1+Y=\mathbb E e^{tT}$ at a node is $e^t\prod_j(1+pY_j)$ over possible children. Coefficientwise
$$
 t+\sum_jpY_j\ \preceq\ Y\ \preceq\
 (t+\sum_jpY_j)(1+Y).
$$
For the second inequality every positive-degree term can be marked at an exponential factor or a used child. Hence $Y\preceq t+\sum_j pY_j+Y^2$. At each order propagate the linear term down the tree. Its walk sum is bounded by $N$ even with an excluded parent, while products at lower orders are bounded inductively. Use $N\le G$ and monotone convergence. This argument does not assume a common positive convergence radius for the exponential series.

Here are the details of the moment estimates. Say a vector has bound of order $i$ with constant $K$ if its decreasing rearrangement is at most $K(n/j)^{i/r}$ and its supremum at most $K U^i$. Such bounds multiply with orders adding and a constant factor for bounded orders, by applying the two rearrangement bounds at $\lceil j/2\rceil$. For $is>r$ bounded away from equality this gives
$$
 \|v\|_s\le C K d^{1/s}U^i \tag{3}
$$
by splitting the sum at $j=d$.

For $1\le i\le5$, $f_i$ has bound of order $i$ with a fixed constant. The case $i=1$ is (2). For $2\le i\le5$, $G$ preserves the rearrangement estimate since $s=r/i$ is interior. Explicitly, for data of rearrangement at most $(n/j)^{1/s}$, split at level $x$ and apply the strong estimates at $s_-<s<s_+$ to the part above and below $x$ respectively. The corresponding sums of powers are at most $C n x^{s_\pm-s}$ by tail integration. Markov's inequality bounds the count above $2x$ by $C n x^{-s}$. The sup estimate follows by $Gv=v+PGv$ and the same top-$d$ sum as in (2). Induction proves the assertion.

For $k\ge6$ we have
$$
 \|f_k\|_{5/4}\le C^k d^{4/5}U^k,\qquad
 \|f_k\|_\infty\le C^k U^k. \tag{4}
$$
If both indices are at most five, their product has the required norms by (3), since $6\cdot5/4>r$. Otherwise use the large index in $\ell^{5/4}$ and the other in supremum. Applying $G$ preserves these bounds up to a fixed factor by the strong estimate at $5/4$ and $\|Px\|_\infty\le m d^{-4/5}\|x\|_{5/4}$. The product recursion costs at most an exponential in $k$. Indeed the normalized constants are bounded by a sequence $c_1=C_1$, $c_k=C_2\sum_{i+j=k}c_i c_j$ over positive indices, taking the first constants large enough to cover orders through five. These are rescaled Catalan numbers.

For $k\ge12$ in each split take $j\ge6$ by interchanging indices. Then $\|w f_i\|_5\le C^{i+1}d^{1/5}U^{i+1}$ by (3) for $i\le5$ or by (2) and interpolation of (4) otherwise. By symmetry of $G$,
$$
 \mathbb E L(G)^{k+1}\le\sum_v\mathbb E|C(v)|^k
 \le k!\sum_v f_k(v)=k!\sum_{i+j=k}\langle w f_i,f_j\rangle
 \le k! C^k d U^{k+1},
$$
where $C(v)$ is the cluster of vertex $v$. Take $k=12+\lceil\log(2d)\rceil$ and apply Markov. The lower median is at most $C\log(2d)(n/d)^{\gamma_d}$. For $d>\sqrt n$ this is $O(n^{\gamma/2}\log n)$. For $d\le\sqrt n$ set $x=d/\log n$. After factoring out $(n/\log n)^\gamma$, the remaining expression is bounded by
$$
 C(\log(2\log n)+\log^+x)x^{-\gamma}e^{-c/(2x)}=O(\log\log n).
$$
This proves the upper bound.

## 5. Layer pairs with mixing and tight degree bounds

We give a self-contained existence argument so even the first few layers can have size of order the degree. Let $D$ now be a large integer scale, and write
$$
 A=\lfloor D e^a/2\rfloor,\qquad B=\lfloor D e^{-a}/2\rfloor .
$$
For any $N\ge100D$ let $N'=\lceil AN/B\rceil$. Thus $2N\le N'\le3N$ and $B-1<AN/N'\le B$. There exists a simple bipartite graph with these part sizes, rows of degree $A$, columns of degrees $B-1$ or $B$, such that **either uniform-neighbor transition contracts row vectors of sum zero in ordinary Euclidean norm by a factor at most $\theta=1/4$**.

Here are details. For an arbitrarily small fixed $\delta>0$ we first obtain a zero-one matrix $E$ of these margins with
$$
 |{\bf1}_S^T X{\bf1}_T|\le \delta D\sqrt{st},\qquad
 X=E-\frac{A}{N'}{\bf1}{\bf1}^T,\qquad s=|S|,\ t=|T|. \tag{5}
$$
Sample independent uniform $A$-subsets for the rows, then condition on one prescribed balanced column vector. This conditioning costs at most $(C D)^{N'}$ in probability ratios. Indeed a balanced vector is most probable. Moving one unit from a larger column to one smaller by at least two can only increase its count. Fix the other columns entrywise, then the rows requiring exactly one of these two columns give binomial coefficients increasing toward balance. All balanced vectors are equiprobable, and there are at most $\binom{AN+N'-1}{N'-1}\le(CD)^{N'}$ column vectors.

For $s,t\ge\eta N$ with fixed $\eta>0$, in the unconditioned model the cut count is a sum sampled without replacement in each of $s$ independent rows. Expose the $sA$ draws in order. Doob increments have modulus at most one by interchanging two possible draws in the remaining permutation. The exponential moment of each centered increment is at most $\exp(u^2/2)$ at argument $u$ by convexity. Thus a failure for a fixed cut costs at most $2\exp(-\delta^2 D^2 st/(2sA))$. Even after conditioning and summing over at most $2^{N+N'}$ cuts this tends to zero uniformly as $D$ increases.

For the smaller cuts work directly with the uniform simple graph of the prescribed margins. Given any feasible list of at most $AN/4$ forced edges, the conditional probability of one more specified edge $ij$ is at most $C D/N$. Indeed from a graph containing $ij$ one can switch $ij,kl$ to $il,kj$ using an unforced edge $kl$ with both new edges absent. At least $AN-AN/4-2AB\ge AN/2$ choices work. In reverse there are at most $AB$ choices. Double counting proves the bound, also when a requested extension has probability zero.

Each absolute cut discrepancy is at most $2D\min(s,t)$. Thus a violating nonempty cut has $\max(s,t)\le C_\delta\min(s,t)$. For $v=\min(s,t)<\eta N$, choose $\eta$ small depending only on $\delta$. The expected reference count $Ast/N'$ is less than $\delta D\sqrt{st}$. A violation therefore needs at least $k=\lceil\delta D\sqrt{st}\rceil$ edges, with $k\le AN/4$. The switching bound and a union bound give probability at most
$$
 \binom{st}{k}(CD/N)^k\le(C_\delta'v/N)^k.
$$
There are at most $\exp(C_\delta''v\log(eN/v))$ cuts at this $v$, by the size ratio and the binomial bound. Decrease $\eta$ until $\log(N/(C_\delta'v))\ge\frac12\log(eN/v)$. Summing over $v\ge1$ now costs $o(1)$ as $D\to\infty$, uniformly in $N$. This proves (5).

For clarity, (5) implies $\|X\|_{2\to2}\le\varepsilon D$ for any prescribed $\varepsilon>0$ by choosing $\delta$ small. For unit vectors on the two sides group absolute coordinates into bands $(2^{-i-1},2^{-i}]$ and $(2^{-j-1},2^{-j}]$ of sizes $s_i,t_j$. On $|i-j|\le R$ apply (5) by integrating subset indicators in each band and separating signs. The resulting sum is at most
$$
 4\delta D\sum_{|i-j|\le R}2^{-i-j}\sqrt{s_i t_j}
 \le 16(2R+1)\delta D
$$
by Cauchy–Schwarz for each difference. On $j>i+R$ the second absolute coordinate is at most $2^{-R}$ times the first, so use absolute row sums at most $2D$ against the squares of the first coordinates. Use column sums for the other tail. Choose $R$ large and then $\delta$ small. Forward transition is $E/A$, and backward transition differs from $E^T/B$ in norm by $O(1/D)$ since column degrees differ by at most one and $\|E\|\le\sqrt{AB}$. Constant matrices annihilate zero-sum row vectors and stochastic steps preserve their zero sum. This proves the claimed contraction.

## 6. Graph, seed and free branching

Fix $D=\lceil K\log n\rceil$ with a sufficiently large absolute $K$ to be chosen, $N_0=100D$, and $N_{j+1}=\lceil AN_j/B\rceil$. Take the largest $H$ for which the layers $0,\ldots,H$ and an extra disjoint clique $K_{D+1}$ fit. Use the bipartite graphs of §5 between successive layers. Also put a clique on $B$ vertices in layer zero. Pad with isolates. All degrees are at most $hD$ since $A+B\le hD$. Positive weights $e^{-aj}$ on the layers give weighted adjacency row ratios at most $A e^{-a}+B e^a\le D$ (the initial clique contributes at most $B-1$ instead of $Be^a$). Therefore the disjoint clique pins $\lambda=D$ and $p=q/D$ exactly.

Put $\rho=e^{2a}$. Since $A/B=\rho+O(1/D)$, geometric summation including the ceiling errors gives
$$
 H=O(\log n),\qquad N_j\asymp D\rho^j,\qquad
 H=\log_\rho(n/D)+O(1).
$$
These estimates hold uniformly for large $K$ and sufficiently large $n$ since $H/D\le C/K$.

With probability tending to one, the initial $B$-clique contains an open connected seed of $\ell=\lfloor c\log D\rfloor$ vertices for a small absolute $c>0$. Try up to $\lfloor\sqrt D\rfloor$ paths, each time starting at an unused vertex and testing for a live edge to a fresh vertex from the current tip. Mark visited vertices used. New tips have untested edges to all remaining fresh vertices, still at least $B/2$ in number. Each step has probability at least a fixed $c_1>0$ of success. The conditional chance of completing an attempt is at least $c_1^{\ell-1}$, enough for the assertion. Use an independent random ordering to make the ordered seed labels uniform without replacement in that clique conditional on success. Ignore all internal clique edges in the subsequent exploration.

Starting independently at each seed label, run a free branching process with vertex labels and levels. Stop on reaching $H$. Else make independent Poisson numbers of forward and backward children with means
$$
 \alpha=pA,\qquad \beta=p(B-1),
$$
omitting backward moves at 0. Choose labels independently with replacement among corresponding neighbors. Total mean is at most $m$. We will stop all paths also after $J=\lceil C_1 H\rceil$ steps, with $C_1$ a fixed sufficiently large constant.

Let $t$ be the smaller positive root of $\alpha/t+\beta t=1$. Then
$$
 t=\frac{2\alpha}{1+\sqrt{1-4\alpha\beta}}
   =e^{a-b}+O(1/D),\qquad t^H\asymp(n/D)^\gamma.
$$
In particular one can assume $1.05<t<1.15$. A level path from $i$ to $j$ has expected multiplicity equal to $t^{j-i}$ times its probability for a walk with up probability $\alpha/t$ and down probability $\beta t$. Here up means toward $H$. This walk has drift bounded below by a positive constant. For a free tree started at level $i$, the expected number of visits to $j$ including generation zero is at most
$$
 C t^{j-i}. \tag{6}
$$
Indeed even on the whole line each visit has probability at least the drift of being the last one, by the biased walk hitting formula (the ratio of down to up probabilities to the power of the starting height is harmonic). Killing on a step below zero and stopping at $H$ only decrease the count.

Incidentally, the upper tail in §3 is consistent with these parameters. A typical growth scale from level $i$ is $t^{H-i}$ while the number of starting vertices is of order $D\rho^i$. The equality $\rho^\gamma=e^{a-b}$ explains the critical power, but we will use a second moment and a separate collision estimate for the actual lower bound.

From level zero the expected number of terminal labels at $H$ by time $J$ is at least $c_2t^H$. The tilted walk has a fixed positive chance never to hit $-1$, and the probability its unrestricted position at $J$ is less than $H$ tends to zero by the variance bound if $C_1$ is large. The terminal count from one seed has second moment at most $C t^{2H}$. For distinct terminal particles, split the two paths at their last common ancestor. Independent Poisson offspring have ordered factorial moments equal to products of means, so (6) bounds the expected pair count by
$$
 C\sum_{i=0}^{H-1}t^i(t^{H-i})^2\le C't^{2H}.
$$
The diagonal is already bounded by (6). The level law is independent of the labels. The $\ell$ independent trees therefore have at least $c_2\ell t^H/2$ terminal particles with probability tending to one, by Chebyshev.

## 7. Loss due to collisions

Process nodes in order of generation with the whole seed marked first. Keep a child only on first discovery of its label, and discard the descendants of discarded nodes. This retained tree forest lies in a single open cluster under a coupling. In fact the Poisson counts to distinct neighbors are independent, with intensity at most $p$ each, so the chance of at least one hit is at most $p$. Only edges from a processed vertex to undiscovered vertices matter. They are fresh undirected bonds, and one can augment each hit indicator with an independent extra chance conditional on no hit to obtain a Bernoulli $p$ test. Ignore these extra successes. Unused bonds can be filled in independently. The seed paths connect all roots.

We bound the expected lost terminals by counting pairs of equal labels in the free forest. Charge to the later member all its terminal descendants, including itself if terminal. This overcounts, since every lost lineage has a first discarded child. Conditional on the paths to the two particles the expected cost of the charge at level $j$ is at most $Ct^{H-j}$ by (6). For an ancestor pair charge the descendant. For disjoint arms one may even charge both, avoiding dependence on tie order. Formally the sums can be taken over prescribed pairs of level paths with descendant expectations inserted by branching at their endpoints.

For any prescribed level path of length at most $J$, uniform initial mass on its starting layer evolves to a probability vector bounded by $C/N_j$ at the final layer $j$. Each step sends a density relative to uniform to one of supremum at most $1+O(1/D)$ times as large, by the degree bounds $A$ and $B-1,B$ and the exact average column degree. The product is bounded since $J=O(D)$. The same holds with a bounded initial density. Thus for **different seeds** the equal-label probability is at most $C/N_j$ conditional on level paths, since the joint initial law is bounded by a constant times independent uniforms on layer zero. Using (6), their total expected charge is at most
$$
 C\ell^2\sum_{j=0}^H t^{2j}t^{H-j}/N_j\le C'\ell^2 t^H/D. \tag{7}
$$

From a fixed starting vertex, any path of length $l\ge1$ instead has maximal atom at most
$$
 C/N_j+(C/D)\theta^l. \tag{8}
$$
For $l=1$ use the minimum degree in that direction. For $l\ge2$ subtract the distribution from a uniform start. After one step the difference has Euclidean norm $O(D^{-1/2})$ by the atom bound. Contract it for the next $l-2$ steps by §5 and use the Euclidean column norms $O(D^{-1/2})$ of the final transition. The fixed factor $\theta^{-2}$ is absorbed in $C$.

For two distinct particles of the **same seed**, let the last common ancestor be at level $i$ and arm lengths be $l_1,l_2$. One arm can be empty. Conditional on its label and the two level paths, use (8) on the longer arm. In the two positive length case the outgoing choices are independent under the ordered factorial-moment sum, even if both choose the same neighbor. In the zero-length case the short arm just specifies the ancestor. This yields two contributions. Equivalently, for fixed positive arm lengths the first step from the branching location contributes a factor $\mathbb E[N_s(N_t-\mathbf1_{s=t})]=\lambda_s\lambda_t$ for offspring counts in directions $s,t$ of means $\lambda_s,\lambda_t$. The two labels then have the product transition kernel. For an empty arm only the first moment for the other arm is used.

* For $C/N_j$, sum over paths using (6) for both arms and the expected number of ancestors. Including empty arms in the bound gives
$$
 C\ell\sum_{i,j=0}^H t^i t^{2(j-i)}t^{H-j}/N_j
 \le C'\ell t^H/D
$$
since $\sum_i t^{-i}$ and $\sum_j(t/\rho)^j$ are bounded.
* For $(C/D)\theta^{\max(l_1,l_2)}$, the summed two-arm multiplicity for fixed lengths from a given ancestor is at most $m^{l_1+l_2}$, by the same factorial-moment identity. Count only equal final levels in the charge, use $t^{H-j}\le t^{H-i}t^{l_1+l_2}$, then drop the final level restriction in the multiplicity bound. This costs at most
$$
 \frac{C\ell}{D}\sum_{i=0}^H t^i t^{H-i}
 \sum_{l_1,l_2\ge0}(mt)^{l_1+l_2}\theta^{\max(l_1,l_2)}
 \le C'\ell t^H(H+1)/D
$$
because $mt\sqrt\theta<1$.

Together with (7) the lost fraction in units of $\ell t^H$ has expectation at most $C(\ell+H+1)/D$, with $C$ independent of sufficiently large $K$. Choose $K$ so large that Markov bounds the chance of losing $c_2\ell t^H/4$ terminals by less than $1/4$ for all sufficiently large $n$. Including the seed and free-tree failures, with probability strictly above one half we have at least $c_2\ell t^H/4$ **distinct connected vertices**. Since $\ell\asymp\log\log n$ this proves the matching lower bound for the stated median, for every sufficiently large $n$. $\square$

Only the fixed margins and quantile in the card are claimed. Existence of the layer graphs is probabilistic. The accompanying finite tests are diagnostics, with no use of numerical extrapolation in the theorem.
