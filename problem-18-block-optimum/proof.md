# An optimum over disjoint blocks of at most sixteen sites in the square-lattice exploration comparison

Denis Titov · Independent researcher · Candidate proof for independent review

## Statement and scope

Write $p$ for the independent open probability on the matching (king) lattice and $q=1-p$ for the desired lower bound on the square-lattice site threshold. Consider the exploration comparison of [OpenPhysics-Bench, Problem 18](https://openrsi.foundation/openrsi-physics/#task-site-percolation-square), with the specification in its [evaluation package](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/site-percolation-square). There are two linearly independent integer translation vectors, a disjoint block of at most 16 sites per coarse vertex, any allowed sublists of king contacts, a connected open core, and invariant nonnegative message cones satisfying the root, propagation and three-child dominance tests. In particular the tests apply to every formal generator combination, whether or not the combination occurs in a particular exploration order.

**Theorem.** The largest $q$ in this certificate family with the specified nine-digit rational format is
$$
L=\frac{302622287}{543514296}.
$$
Even if coordinate, type-count and ray-count limits are removed, every certificate with $q\ge139/250$ uses the ordinary two-site domino up to symmetries and labelling. With arbitrarily large rational coefficients and denominators, the supremum is $q_* = 0.556788090446106685\ldots$, specified by two equations in §5. In particular $0.560$ cannot be achieved by increasing the block size up to 16 in this family.

The statement is a limit on a proof method. It gives no upper bound of $L$ on the physical critical probability. Other comparisons, overlapping blocks, different history restrictions and larger templates are outside the theorem. The score of the example is incidental. The proposed contribution is the **uniform exclusion of alternative geometries**, not the numerical value for a domino. See [notes](notes.md) for provenance and checks.

## 1. A long straight test forced by the cones

Use a direction with physical translation $g$. Let $T$ be the block at the origin and condition all its sites to be open. On successive independent blocks $T+ig$ impose the event of successful core contacts across each consecutive pair. Write $u$ for the unnormalized incoming likelihood on the current nonempty types and $\pi$ for their unconditional mass function. The first success has probability at least $q$ by the root test. Its incoming likelihood is a root row in the incoming cone. A forward extension with no other observations uses
$$
u'(\beta)=\sum_\alpha \pi(\alpha)u(\alpha) R_g(\alpha,\beta).
$$
Both absent sibling factors may be set to one, the sum of the one-step success and failure messages. Multilinearity gives incoming-cone membership for this extension. The marginal increasing event on the forward child in the dominance test says $\sum\pi u'\ge q\sum\pi u$. By induction the probability of all $m$ successes is at least $q^m$. This only uses the algebraic certificate conditions. No assumption about the actual order of exploring the rest of the lattice is necessary.

Connected cores turn this event into an open path from $T$ to $T+mg$ in the periodic strip $V=T+\mathbb Zg$. Enlarge the event by allowing all king edges within $V$. Set
$$
Q=139/250,\qquad P=111/250.
$$
Whenever $q\ge Q$, raising the unconditioned site probability to $P$ can only help this path. The finitely many conditioned root sites can be kept wired open. We need a crossing probability at least $Q^m$ for every $m$.

A cut argument used throughout is the following. Order layers of the strip so edges can advance by at most one layer, with a fixed number of layers per period. A crossing from the initial to final block must traverse all intermediate layers, apart from a bounded number at the ends depending only on the template. The same applies if the layer pattern repeats only after $b$ periods. If a necessary event over each group of $b$ periods has a multiplicative upper bound $\rho<Q^b$, a crossing is bounded by $\rho^{\lfloor m/b\rfloor-O(1)}$, a contradiction for large $m$. Fixed end losses and a finite union over separated substrips do not change this argument.

## 2. Axial cuts and the remaining determinant cases

By signs and coordinate interchange write $g=(d,e)$, $d\ge e\ge0$, $d>0$. Column $i$ contains a set $W_i$ of heights with $W_{i+d}=W_i+e$. Each site of $T$ represents a distinct orbit modulo $g$. Thus the widths over one period sum to $n=|T|$. Independence gives the necessary inequality
$$
\prod_{i=0}^{d-1}(1-Q^{|W_i|})\ge Q.
$$
In particular all widths must be at least two. Five consecutive columns already violate this inequality at total width at most 16, even if all remaining factors are replaced by one. This is included in the integer check below.

### Interface bound

For neighbouring layers $A,B$ use independent product measures $\mu_A,\mu_B$ with open probability $P$. The kernel $K(s,t)$ equals one if the two open masks have at least one edge between them, zero otherwise. As an operator from $L^2(\mu_B)$ to $L^2(\mu_A)$ it averages in $t$. The probability of a chain of interface events is the inner product of the product of these operators between constant unit vectors. Cauchy–Schwarz bounds it by the product of their norms. This does not assume independence of adjacent interfaces. Hence the product per period must be at least $Q$.

Deleting isolated vertices does not change the norm, by conditional expectation and the constant extension in the ignored coordinates. Adding edges can only increase it, by positivity. To upper-bound a horizontal interface, delete empty common height levels in the union of both sets, compressing gaps. This preserves all old edges. Enumerate each remaining height as left, right or both, taking the lowest occupied level on the left by symmetry. Join sites differing by at most one in height. One can skip isolated-vertex patterns since the initial deletion and compression produce a pattern without isolates.

Here and below [strips.py](strips.py) bounds the norm entirely with integers. On the nonempty masks of the smaller nonisolated side start with $f=1$, zero on the empty mask. After two applications of $KK^*$ use the maximum of $(KK^* f)_i/f_i$ for the next application as an upper bound on $\|K\|^2$. This follows by scaling the positive coordinates to obtain a maximum row-sum bound. The empty row vanishes and every other row has a positive diagonal in $KK^*$. For the optional second filter two rather than three iterations in total suffice. The exact implementation sums the weights of all masks and subtracts the sum over subsets avoiding all neighbours. A subset zeta transform supplies these sums. An application on $k$ summed sites suppresses the common denominator $250^k$. The square root of the final maximum ratio is rounded **up** to a multiple of $10^{-6}$, using integer division and integer square root followed by adding one unit.

For total endpoints at most $2,\ldots,10$ the successive upper numerators over $10^6$ are
$$
444001,\ 553845,\ 690865,\ 719866,\ 787375,\ 808253,\ 851700,\ 866186,\ 895587.
$$
Enumerating ordered positive width tuples that survive the occupation test gives the following maxima of products of these upper bounds. All adjacent width sums in these rows are at most ten.

| Period $d$ | Cap on $n$ | Tuples | Upper product |
|---|---:|---:|---:|
| 2 | 5 | 2 | 0.518207057956 |
| 3 | 10 | 7 | 0.5280194129953125 |
| 4 | 16 | 69 | 0.5261948448625521 |
| 5 | 16 | 0 | no tuple |

Since the two block translations form an integer lattice of index $|\det M|$, disjointness forces $n\le|\det M|$. Both translations have maximum coordinate at most three. If one has absolute components $(3,3)$, up to sorting, it suffices to exclude this strip with 16 sites. Otherwise a $(3,2)$ translation implies $n\le 3^2+2^2=13$. Without either, shifts of maximum coordinate three give $n\le10$ and have just been excluded. For maximum coordinate two the remaining alternatives are $(2,2)$ with $n\le8$ or $n\le5$, the latter already excluded. Only three strip tests remain before the unit-shift case.

## 3. A finite covering of all remaining strips

A substrip is a union of site orbits modulo $g$. For $g=(d,d)$ order the orbits by $z=x-y$. An occupied level is a nonempty subset of the $d$ residues $x\bmod d$. Gaps greater than two between occupied levels cannot be crossed. For $g=(3,2)$ one integer $s=2x-3y$ labels each orbit, and gaps greater than five cannot be crossed. Split at these gaps. There are only finitely many pieces and a path stays in one of them. Enlarge each piece to the full site cap by adjoining orbits at consecutive new levels. An open crossing in the original piece persists. The enlargement need only be periodic in this one direction. A translation makes the first occupied level zero.

### 3.1 Counting edges across diagonal cuts

Pair the values $2i,2i+1$ of $t=x+y$ into one layer. A king step advances by at most one layer. On the last line of a layer and first line of its successor, possible sites alternate by the coordinate $z=x-y$. Steps of size one in $z$ between these lines form a path. A $(1,1)$ step joins an inner site to at most one outer site at the same $z$, a leaf. Thus, after deleting isolated vertices, each interface component is a consecutive path of inner sites with any subset of pendant leaves, including the single-edge case.

For $(2,2)$ and $(3,3)$ a period consists of two and three layers respectively. Each layer must have at least two sites by the occupation argument. So two adjacent layers together have at most 8 and 14 sites respectively. For $(3,2)$ two periods give five layers with 26 sites. Two adjacent layers cover just four $t$ values, hence at most one point per orbit modulo $(3,2)$, at most 13 sites.

The routine **zig** enumerates the path length, starting side and binary leaf word of each component up to 14 vertices. Reversing the spine reverses the word and changes the starting side exactly for even spine length. Components form a multiset, with repetitions allowed. Overcounting is harmless. The routine visits 28,919 component lists. Let $H(v,j)$ be the maximum upper norm numerator for $v$ nonisolated endpoints and $j$ edges. To bound products, start with $V_0(0,0)=1$ and take
$$
 V_{i+1}(a+v,b+j)=\max\{V_i(a,b) H(v,j)\}
$$
over all producing indices. Interfaces with no edge are impossible. Discard totals of endpoints above twice the total sites in the period under test, since each layer occurs on two sides. For $k$ interfaces spanning $b$ periods the product numerator must be at least $10^{6k}Q^b$. The routine **edge_budget** gives the following necessary counts.

| Shift | $k$ | $b$ | Sites | Minimum total crossing edges |
|---|---:|---:|---:|---:|
| $(2,2)$ | 2 | 1 | 8 | 12 |
| $(3,3)$ | 3 | 1 | 16 | 24 |
| $(3,2)$ | 5 | 2 | 26 | 33 |

Count directed increments $(1,1),(1,0),(0,1)$ per single shift period with weights $2,1,1$, respectively. Call this count $J$. For a diagonal shift, both origins of the layer pairing must pass. A step advancing $t$ by one crosses for one origin and a step advancing it by two crosses for both. Summing gives exactly $J$. For $(3,2)$ the parity of $t$ changes after one shift, hence the count over two periods for one origin already equals $J$. The necessary lower bounds on $J$ are **24, 48 and 33**.

### 3.2 Enumerating the strips

On a diagonal use a word of masks $A_z$ of $x\bmod d$, with nonempty first and last masks and no two consecutive empty masks. Denote cyclic addition of one to each residue by $\sigma$. Writing $C=A_{z-1}$ and $B=A_z$, the contribution on appending the new level is
$$
 2|B\cap\sigma B|+|C\cap B|+|\sigma C\cap B|.
$$
The first summand counts all directed diagonal steps, including both distinct starting residues at $d=2$. For axial steps one can orient the corresponding unordered pairs by increasing $z$. A representative at residue $x$ is $(x,x-z)$.

In the oblique case start at zero and append successive gaps from 1 to 5. A new level $s$ contributes twice the presence indicator at $s-1$, plus the indicators at $s-2$ and $s-3$. Indeed the three increments change the orbit index by $-1,2,-3$. Take the representative with $x=2s\bmod 3$ and $y=(2x-s)/3$.

The routines **diagonals** and **slants** compute the maximum remaining contribution recursively from the previous mask or the last three occupancy bits, and the unused site count. The base case at zero sites contributes zero. A zero mask must be followed by a nonempty one. A prefix is discarded only if its maximum possible completed count misses the necessary lower bound.

### 3.3 Testing the residual strips

For an integer $r$ wire the entire initial column open, and let $b_r$ be the probability at $P$ of a path to the column $rd$ steps to its right in the closed interval of columns. This event depends only on the $rn$ new sites. Every long crossing forces the event on each successive such interval. Between the last hit of the left boundary before the first hit of the right boundary, the path stays in the interval. The first column of each new interval costs nothing and is not tested, so these necessary events use disjoint random sites. Translation by $rg$ preserves their probabilities. Thus **one** inequality $b_r<Q^r$ at any finite $r$ excludes the strip.

To compute $b_r$, keep the connected partition of all open sites of the last column in the whole prefix, marking the component that touches the wired source. For each new mask, join vertical neighbours and all adjacent old and new sites, identify the old classes, then restrict to the new column. A component no longer meeting the frontier cannot reappear except through connections already recorded. A lost source kills the transition. Unmarked components are retained, so later paths can go backwards. Each mask of size $j$ on $h$ sites has integer weight $111^j139^{h-j}$, with common denominator $250^h$. After $r$ periods the sum of surviving weights is compared strictly against $139^r250^{(n-1)r}$.

The main computation first applies the cheaper occupancy and interface bounds to the actual columns and both choices of diagonal pairing. These filters only save time. See [strips.txt](strips.txt).

| Shift | Words meeting $J$ | Requiring the partition test after filters | Largest $r$ used | Remaining |
|---|---:|---:|---:|---:|
| $(2,2)$ | 8 | 4 | 13 | 0 |
| $(3,3)$ | 2,952 | 45 | 3 | 0 |
| $(3,2)$ | 4,878 | 112 | 3 | 0 |

[A second implementation](audit.py) counts the entire histogram of $J$ without the maximum-completion pruning. It checks uniqueness, actual increment counts in physical coordinates and agreement in every retained bin. It uses the same generated words, factors out translation, simultaneous inversion and, on diagonal strips, coordinate exchange, and **bypasses all subsequent interface filters**. Inversion reverses the crossing direction, for which the same long-path condition is necessary. It recomputes connectivity by taking the new neighbours of each old component as a hyperedge, closing connected sets under these hyperedges and vertical pairs. All 5, 300 and 2,455 representatives fail, respectively. See [audit.txt](audit.txt). These are two local computations, not an external review.

## 4. The two-site geometry is forced

With both shifts of maximum coordinate one, the determinant is at most two in absolute value. One site gives at most $p<q$ at the root. Thus $n=2$ and the shifts must be the two diagonals. The difference $w$ of the two sites has odd coordinate sum, since these diagonals generate the even-sum sublattice.

Each diagonal needs a contact between different labels. Otherwise a straight run requires at least one same-label open pair between every two successive blocks. We may ignore the core rule and use both same-label edges. The interface norm for this matching of size two is less than $0.5349711<Q$, by the same integer calculation as in §2, now on masks of the two sites in a block.

Consequently $w$ is within one in sup norm of one of $\pm(1,1)$ and one of $\pm(1,-1)$. Their two closed unit boxes intersect in an axial segment of length two with an endpoint at zero. Odd parity leaves only an axial unit vector. Choose the template and orientations as
$$
T=((0,0),(0,1)),\quad g_E=(1,1),\quad g_N=(-1,1).
$$
Each forward contact list can include the two same-label edges and the top-to-bottom edge only. A missing same-label edge would leave at most one reachable target label in one of the two orientations. Its root success probability is at most $p$. Thus all three edges are forced in each list. The two adjacent sites have a single open component whenever either is open, for either core rule.

## 5. An unavoidable message and event

Call E and N forward and W and S backward. In the order bottom only, top only, both, the masses are $(pq,pq,p^2)$. The forward contact rows are $(1,0,1),(1,1,1),(1,1,1)$. Backward exchanges the first two labels at both ends. Thus the forward one-step success probabilities are $(p,u,u)$ with $u=1-q^2$. The root requires $q\le u$, hence $q<0.619$.

Normalize forward child messages as $(1,r,r)$ and forward incoming messages as $(1,1/a,1)$, interchanging the first two entries for backward. We only need to **force** some such vectors, even if other generators do not have these forms. The forward failure message has $r=q$, the success message has $r=1+q$ and the all-ones vector has $r=1$. The root gives $a=1$. Direct summation gives the following updates.

* Enter a forward child with two forward descendants of ratios $b,c$ and a backward descendant of ratio $h$. Its success message has $r'=1+q/[h(p+q/(bc))]$.
* For a new forward incoming message after forward entry, take the other forward sibling of ratio $b$ and backward sibling of ratio $c$. Then $a'=1+q/[b(p+q/(ac))]$.
* After backward entry, both remaining siblings are backward, of ratios $b,c$. Then $a'=1+q/[a(p+q/(bc))]$.

In the first update choose $h=q$ and $b=c=r_j$. In the second choose $b=q,c=r_j,a=r_j$. Starting at $r_0=1$, induction and multilinearity force both message kinds in every corresponding cone with parameter
$$
r_{j+1}=1+\frac{1}{p+q/r_j^2}.
$$
This uses only the two allowed orientations and their mirrors, including the case of continuing in the same direction. The sequence increases to the unique $R=R(q)>1$ satisfying
$$
 f(q,R)=(R-1)(1-q+q/R^2)-1=0.
$$
Indeed $f_R=p+q(2-R)/R^3\ge p-q/27>0$ for $R\ge1$, and $f(q,2)<0<f(q,4)$. The update is increasing and fixes $R$. Also $R(q)$ increases since $f$ decreases in $q$ for fixed $R>1$.

Consider the increasing event that at least one of the two forward children succeeds following a forward entry. At incoming ratio $a$, the conditional mass of the bottom-only type is $m=q a/(a+q)$. Both children fail with probability $m q^2+(1-m)q^4$. The required dominance bounds this by $p^2$. Taking the limit of the forced messages gives the necessary condition
$$
 D(q,R)=q^4+q^3(1-q^2)\frac{R}{R+q}-(1-q)^2\le0.
$$
The expression increases strictly with $R$ and with $q$ on our range. For the middle term the logarithmic derivative times $q$ at fixed $R$ is $3-2q^2/(1-q^2)-q/(R+q)>0$. Thus $D(q,R(q))$ has at most one zero.

## 6. Sharp rational cutoff and construction

Put $H=329876098/592462561$. The following exact rational tests bracket the unique zero $q_*$ between $L$ and $H$. In [domino.py](domino.py), bisect the initial bracket $[1,4]$ on the mesh $10^{-32}$, using $f$. At $L$ round $R$ up to $R_L^+$ and at $H$ round down to $R_H^-$. One gets
$$
R_L^+=297597086897080063756204179891939/10^{32},\qquad
R_H^-=297597086897080064304309930677986/10^{32}.
$$
The checks give $f(L,R_L^+)\ge0$, $D(L,R_L^+)<0$, $f(H,R_H^-)<0$, $D(H,R_H^-)>0$. No sign is inferred from a rounded decimal. The same sign tests verify the displayed 18-digit prefix of $q_*$. The two fractions $L,H$ have cross determinant one and denominator sum $1\,135\,976\,857$. Any reduced fraction strictly between them has denominator at least this sum, by adding the two positive integer cross differences weighted by the opposite denominators. Therefore $L$ is the best possible value in the stated format.

For attainment take $q=L$, $B=R_L^+$, and in the two forward cones use the endpoints $r=q,B$ and $a=1,B$. Use the mirrored endpoints in the two backward directions. All coordinates become nonnegative integers by clearing denominators separately on each ray. The root and one-step vectors belong. The first two updates of §5 are at most $1+1/(p+q/B^2)\le B$. The third is at most $1+q/(p+q/B^2)\le B$. All resulting ratios are at least one. This proves both closure conditions.

For completeness, **domino.py** enumerates the 18 nonconstant increasing events $A$ on three bits and checks the following inequality at both incoming endpoints. For $\Pi_A(x,y,z)$ the probability under independent bits with those probabilities, the requirement is
$$
\frac{pq\Pi_A(p,p,u)+(pq/a)\Pi_A(u,u,p)+p^2\Pi_A(u,u,u)}
{pq+pq/a+p^2}\ \ge\ \Pi_A(q,q,q).
$$
Each check uses rational arithmetic. The tightest event at $a=B$ is the forward union, with positive slack about $4.37\cdot10^{-18}$. Multilinearity or linearity after clearing the positive normalizer suffices throughout. The [certificate](submission/certificate.json) uses two rays per cone and three types.

Finally, over $L\le q\le H$ the same file bounds all other event slacks below by $10^{-4}$ at both endpoints, allowing $B$ between the two outer mesh bounds for $R(L)$ and $R(H)$. It lower-bounds each nonnegative numerator factor, upper-bounds the denominator and upper-bounds each target atom. Only the union test at $a=B$ is omitted from this box calculation. For rational $q$ tending up to $q_*$ from below, choose a rational $B$ just above $R(q)$, preserving the strict union test by continuity. This establishes the supremum if numerical size caps are removed. The finite nine-digit optimum needs no limiting construction.

**Verification boundary.** The [official local run](check.json) verifies the example and its 128 closure instances. Sections 1–6, including the exclusion of other templates, require separate mathematical and computational review.
