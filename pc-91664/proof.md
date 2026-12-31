# An explicit strip error bound for anisotropic self-avoiding walks

## 1. Result

For [PC-91664](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91664), write $\mu(t)=\mu(1,t)$ for the growth constant of nearest-neighbor square-lattice self-avoiding walks from zero, with horizontal and vertical weights $1,t$ respectively. Include a factor $z$ per step when computing generating functions.

**Finite test theorem.** Fix $t>0$, $z=1/u>0$ and integer $w\ge1$. For each axis and each $1\le j\le w$, compute the total weight of bridges of span exactly $j$ in that direction, of **all** lengths. If any total exceeds 1, including divergence, then $\mu(t)>u$. Otherwise
$$
 \mu(t)\le u\left((1+wu)(1+wu/t)\right)^{1/(4w)}. \tag{1}
$$
For rational $u,t$ all comparisons are finite rational tests. Thus the same finite bridge data give a quantitative upper error as well as a lower test. At fixed $t$ with bounded $u$, the excess factor is $1+O_t((\log w)/w)$ as $w\to\infty$.

Section 5 gives exact rational endpoint **expressions** for all real $0<r<1$ on a fixed finite grid. The proof of the widths $<1/30$ everywhere and $<1/40$ at $1/10$ is uniform in the outcomes of the tests. It requires no table of large computed strip values. The integers in these expressions are specified by bounded sums of indicators of rational comparisons. Evaluating them at width 400 is extremely expensive. I have not evaluated those selectors at the benchmark ratios. I submit this as a partial result to distinguish the uniform theorem from the task of producing evaluated numerical certificates.

**Background.** See [He, §5](https://arxiv.org/abs/2508.01993) for the lower-bound direction, [Grimmett and Li](https://arxiv.org/abs/1804.05380) for weighted bridges, [Jensen](https://arxiv.org/abs/cond-mat/0409381) for the finite-strip approach and [#16779, §§1–4](https://raw.githubusercontent.com/sultan11th/physics-commons-research/7884eaa8f63fadfd147fb6bed5bac226280e1d7c/pc-91664/proof.md) for irreducible-bridge lower bounds, finite-memory upper bounds and explicit brackets. The latter already meets the targets at $1/10,1/4$, and gives widths $0.042287,0.052153$ at $1/2,3/4$. The new ingredient here is to bound the cost of **returns to the same side** of a strip with the very bridge series used for the lower test. Choosing cut offsets and then combining the two axes makes the width for the entire continuum explicit.

## 2. Bridges and walks inside one strip

Call the coordinate perpendicular to the cuts the height. Use weights $a$ for a normal edge and $b$ for a parallel edge, including $z$. A span-$j$ bridge starts at height zero, ends at $j$, and all vertices after the start have heights in $[1,j]$. It can touch $j$ repeatedly. Denote its sum by $B_j(a,b)$, anchoring the start and summing over endpoints. We use $(a,b)=(z,zt)$ and $(zt,z)$.

If $B_j>1$, choose a finite subfamily of weight greater than 1, then decrease $z$ slightly to $z'<z$ retaining this inequality. Any sequence of these bridges concatenates to a self-avoiding walk. Successive pieces after their initial vertices lie in disjoint strips. The last visits to heights $j,2j,\ldots$ recover each cut time, and the final height determines the number of pieces. Consequently the total walk series diverges at $z'$, proving $\mu(t)\ge1/z'>u$.

Now fix an orientation with $B_j\le1$ for $1\le j\le w$. All walks confined to $w$ consecutive heights have finite weight sum from a fixed start. Here and below translations and reflections in lines of constant height preserve weights. To see finiteness:

* A walk strictly above its starting height after time zero, of height range at most $w$, splits at the last maximum. Its first piece is a bridge. Reflect the remainder in that maximum, starting there. If nonempty, it is now a strict half-space walk of strictly smaller range because the old starting level cannot recur. Iterate. The ordered bridge pieces reconstruct the walk uniquely by reversing these operations. Including the empty walk, the sum is at most $\prod_{j=1}^w(1+B_j)$ by strict decrease of the positive spans.
* Cut any confined walk at its last minimum and reverse the part before the cut. Both arms are weakly above their common start. Prepend to each a normal step from one level below. Neither new initial point was previously used on that arm. Each extended arm is a strict half-space walk of range at most $w$. The two anchored shapes determine the old walk by gluing at the cut and translating to the given original start. Dropping mutual avoidance gives a uniform bound $C=a^{-2}\prod_{j=1}^w(1+B_j)^2$. This also handles empty arms.

Cut the plane into strips of $w$ consecutive heights. Consider a piece **including** its incoming crossing but ending at the vertex just **before** its outgoing crossing. Assume the latter exists. The point before the incoming crossing and its direction are fixed. Reflect if needed to place the strip at heights $1,\ldots,w$ and the incoming edge at $0\to1$.

1. If it exits at the opposite side, the piece is a bridge of span $w$, so contributes at most $B_w$.
2. If it exits at the entry side, the walk within the strip starts and ends at height 1. Cut it at its last highest vertex, of height $j$. The initial arm with incoming crossing is a span-$j$ bridge. Reverse the final arm, prepending a step from 0 to 1 to it as well. This gives a second span-$j$ bridge, even when the arm is empty. The ordered shapes recover the walk, since the two top endpoints are glued and the initial position is fixed. The pair counts one extra normal edge, giving the upper bound $\sum_{j=1}^w B_j^2/a$. For an immediate return forbidden by self-avoidance, overcounting is harmless.

Thus the cost of a complete visit is at most
$$
 B_w+a^{-1}\sum_{j\le w} B_j^2\le 1+w/a=:K. \tag{2}
$$
There is no extra choice between two exit directions once the visit type is specified. The start for the next visit is fixed by translation to the current endpoint.

## 3. The seam count in two directions

Consider $n$-step walks with exactly $n_x$ horizontal and $n_y=n-n_x$ vertical steps. Among the $w$ shifts of vertical seams between adjacent columns, each horizontal step crosses one seam for exactly one shift. Some shift therefore has $k\le n_x/w$ crossings for this particular walk. Sum over the possible shifts and such counts, dropping interactions between visits and ignoring length restrictions on the pieces. At $k=0$ the sum for a shift is at most $C$. At $k\ge1$ the initial piece costs at most $C$, there are at most two choices of first crossing direction, the $k-1$ complete visits cost at most $K^{k-1}$, and the last piece with its incoming crossing costs at most $aC$. These estimates depend only on the initial column within a strip, uniformly in its location. In particular there is no factor exponential in $k$ other than the one from (2).

The weight, including fugacity, in this step-count class is at most a constant times $(n+1)K_x^{n_x/w}$ with $K_x=1+wu$. Applying the argument to horizontal seams also bounds it by a constant times $(n+1)K_y^{n_y/w}$ with $K_y=1+wu/t$. Both estimates apply to the **same** class, regardless of which shifts were used. For $A=\log K_x,\ B=\log K_y$,
$$
 \min(n_x A,n_y B)\le n\frac{AB}{A+B}\le\frac n4(A+B).
$$
Summing over $n+1$ classes, taking $n$th roots and removing $z$ proves (1).

## 4. A finite exact predicate for the infinite sums

For clarity here is a specification of the arithmetic in `check.py`. It also defines each integer in §5 independently of a particular execution order.

A bridge starts with a normal edge from 0 to column 1. The remaining path is in columns $1,\ldots,j$. Keep that initial edge as a marked stub of weight $a$ and add a marked terminal stub of weight 1 on column $j$ at the endpoint. The two marks distinguish the orientation even for $j=1$. Translate only in the parallel direction, making the bottom occupied row row zero. Anchoring the first mark at parallel coordinate zero instead gives the inverse translation.

Sweep rows from bottom to top. After each row the open path components are represented by matched pairs of ports. A port is a column of an edge to the next row or a terminal already used. For each new row:

* Choose a subset of the $j-1$ horizontal in-row edges (in these coordinates they have weight $a$) and the unused terminal stubs to introduce. The edges from below are given. Each occupied vertex has degree two including stubs. Thus degree above two is rejected, degree one requires an upward edge of weight $b$, degree two forbids one, and degree zero leaves the vertex empty.
* Glue the pairs along the new edges. Reject cycles. Reject blank rows. If both terminals have been connected, accept and stop exactly when no other component remains, otherwise reject. The empty starting state has no incoming transition.

Every accepted row sequence is one simple path and conversely a path determines each row uniquely. Multiple row choices giving a common transition add their weights. A connected path cannot skip an intermediate row. The finite state set uses only subsets and pairings of $j+2$ ports.

Remove states not on a start-to-accept route. For each intermediate state $v$, eliminate it by adding $T_{iv}T_{vk}/(1-T_{vv})$ to each surviving $T_{ik}$ if $T_{vv}<1$, then removing $v$. This sums all possible consecutive loops at that state. If $T_{vv}\ge1$, positivity and liveness imply divergence, since the loop may be repeated arbitrarily between fixed entry and exit paths. Each current edge represents paths whose internal states have already been removed, so this decomposition is unambiguous. At termination the start-to-accept entry is the exact $B_j$. Only rational operations, comparisons and a finite graph search are needed.


## 5. Rational bounds on a finite cover

Let $S=10^6,\ T=10^4,\ w=400$. Partition $0<r<1$ by $m=\lfloor Sr\rfloor$ into at most $S$ cells and write $t=m/S,\ b_1=(m+1)/S$. Monotonicity gives $\mu(t)\le\mu(r)\le\mu(b_1)$, with $\mu(0)=1$. If $t>0$, the stepwise comparison gives $\mu(r)\le\mu(t)(m+1)/m$ too. No algorithm for deciding equality of arbitrary real inputs with grid points is necessary: the indicated inequalities on each cell hold on its closure within $(0,1)$.

### 5.1. The low cells

For $0\le m\le17000$ use
$$
 [L,U]=[1+2t-2t^2,\quad 1+4b_1-10b_1^2].
$$
The vertical-normal span-one series is $zt(1+z)/(1-z)$ when $0<z<1$. Its threshold gives the positive root of $P^2-(1+t)P-t=0$ as a lower bound by §2 and continuity in $z$. At our proposed lower endpoint the polynomial is $-6t^3+4t^4\le0$. For the upper bound, dropping all avoidance except immediate reversals gives a two-type transfer with rows $(1,2b_1)$ and $(2,b_1)$, hence positive root of $X^2-(1+b_1)X-3b_1=0$. At the proposed upper endpoint the polynomial is $b_1^2(2-70b_1+100b_1^2)\ge0$. The width is at most $2b_1-8b_1^2+2/S<1/30$.

### 5.2. The other cells

For $17001\le m<S$ and $T\le k\le3T$ define a bit $P(m,k)$ as follows. With $z=T/k$ and $t=m/S$, compute the §4 comparisons for the two orientations in §2 and $1\le j\le400$. Set the bit to one if at least one $B_j>1$ (divergence included), zero otherwise. Define the following integer by a **fixed finite sum**:
$$
 J_m=T+\sum_{k=T+1}^{3T-1} P(m,k).
$$
The bit decreases weakly with $k$. At $T$ the span-one series with parallel weight 1 diverges. At $3T$ the bit vanishes because a positive bit implies $\mu(t)>3$, impossible by the non-reversing count. Thus $P(m,J_m)=1$ and $P(m,J_m+1)=0$. This definition contains no unknown connective constant or limiting test.

The endpoint pair is
$$
 L=\frac{J_m}{T},\qquad
 U=\frac{J_m+1}{T}\,\frac{m+1}{m}\,
 \begin{cases}
 10121/10000 & m<100000,\\
 10105/10000 & m\ge100000 .
 \end{cases}                                                   \tag{3}
$$
Indeed $L<\mu(t)$ by the bridge test. In (1) take $u=(J_m+1)/T\le3$. Write $A$ for the respective last factor of (3). In the first group $t\ge1/128$, in the second $t\ge1/10$. The two integer-power checks in `verify` are
$$
 1201(1+1200\cdot128)<(10121/10000)^{1600},\qquad
 1201(1+1200\cdot10)<(10105/10000)^{1600}.
$$
This proves the upper endpoint. It remains to verify widths without calculating $J_m$. In the first group $L\le1+4t\le7/5$ by the non-reversing polynomial, in the second $L\le3$. For a group with initial index $m_0$ and cap $C_0$ on $L$,
$$
 U-L\le (C_0+1/T)A(1+1/m_0)-C_0.
$$
The two right sides are $4852244207/283350000000$ and $63262732021/2000000000000$, respectively, both below $1/30$. At $m=100000$ retain the smaller cap $7/5$ and the second group's factor. This gives width below $1/40$. These comparisons cover every cell including the transitions. The proof is independent of how large the graph in §4 is.

For explicitness the four pairs from (3), in order $1/10,1/4,1/2,3/4$, are
$$
\begin{aligned}
&\left(\frac{J_{100000}}{10000},\frac{(J_{100000}+1)10105\cdot100001}{10^8\cdot100000}\right),\\
&\left(\frac{J_{250000}}{10000},\frac{(J_{250000}+1)10105\cdot250001}{10^8\cdot250000}\right),\\
&\left(\frac{J_{500000}}{10000},\frac{(J_{500000}+1)10105\cdot500001}{10^8\cdot500000}\right),\\
&\left(\frac{J_{750000}}{10000},\frac{(J_{750000}+1)10105\cdot750001}{10^8\cdot750000}\right).
\end{aligned}
$$
These are finite rational expressions, not a table of evaluated numerators. For immediate evaluated pairs at the first two ratios, [#16779](https://github.com/OpenRSI-Foundation/physics-commons/issues/16779) already gives $(1235314,1258417)/10^6$ and $(1521979,1553221)/10^6$. No numerical improvement of those entries is claimed here.

## 6. A separate conditional shortcut near equal weights

This section is independent of (1)–(3). Suppose one accepts the numerical bounds
$$
 l=2.63332443\le\mu(1)\le 2.6586513=h,\qquad
 \mu(3/4)\le v=2.338521
$$
from the Kamieth and Tomar entries in the [isotropic record list](https://github.com/teorth/optimizationproblems/blob/main/constants/38a.md) and Theorem 3 of #16779 respectively. These are external inputs, including unrefereed calculations. Their numerical certificates have not been revalidated here.

The function $x\mapsto\log\mu(\exp x)$ is convex by Hölder at each walk length and passage to the limit. Joining the two upper endpoints gives $\mu(r)\le h r^\alpha$ on $[3/4,1]$ with $\alpha=\log(h/v)/\log(4/3)>89/200$. Concavity of $r^{89/200}$ gives an upper tangent at 1. Pairing walks with their quarter-turns gives $\mu(r)\ge l\sqrt r$ by the arithmetic-geometric mean inequality applied before taking roots. On $[19/20,1]$, $\sqrt r\ge1-0.507(1-r)$ by squaring. Thus for the cells $950000\le m<S$ the evaluated linear rule
$$
 [l(1-0.507(1-t)),\quad h(1-(89/200)(1-b_1))]
$$
has width below $1/30$ by checking both extreme cells (the width is affine). At $r=19/20$ the endpoints are $5133139311399/2000000000000$ and $5198994983349657/2000000000000000$. None of these numerical assumptions is needed for the finite test theorem.

## 7. Reproduction

Run `python3 -IB check.py` with assertions enabled. It checks the rational constants, all 17,001 small cells, and the extra conditional interpolation arithmetic. It compares the transfer graph against independent path enumeration by both edge counts through length ten at spans one through four, checks the span-one closed form and divergence, and evaluates the four lower selectors **at width four**. The executable uses only Python integers and fractions.

For example, `python3 -IB check.py --strip 1/2 4` computes a lower bound. The option `--strip 1/2 400` specifies the algorithm for both endpoints at that ratio, with binary search equivalent to the sum in §5. Its state space and running time are prohibitive at that width. It was not run. There is no hidden numerical input or assumed outcome in the proof of the widths.

