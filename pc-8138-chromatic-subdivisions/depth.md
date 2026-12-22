# Exploring a closed component instead of summing its spanning trees

**Strengthened partial answer to [PC-8138](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8138).** Take any finite loopless multigraph of maximum degree at most $D$. Replace edges by internally disjoint paths of arbitrary individual lengths at least $h$. There are no chromatic roots in $|q-1|\ge D-1$ if
$$ (D=3,\ h\ge3)\quad\text{or}\quad(D\ge4,\ h\ge2). $$
Take $D$ equal to the actual maximum degree to obtain the desired half-plane for this family. For comparison, the sufficient lengths in [4761](https://github.com/OpenRSI-Foundation/physics-commons/issues/4761) were 5, 4, 3, 2 at degrees 3, 4, 5–23, 24 and up. The earlier [leaf calculation](proof.md) covers $D\ge10$ at length two. Here we use a different component estimate. In particular $D=4$ allows parallel edges and graphs of unrestricted size and treewidth.

## Cost of an individual component

Use the centered polymer identity and contraction-deletion from [the first calculation](proof.md). Fix $R=D-1$, $r=|q-1|\ge R$, and let $h$ be the minimum in the displayed theorem. For a connected bridgeless edge set on $v\ge2$ vertices with $v-1+c$ edges ($c\ge1$), put
$$
 L_{vc}=(1-1/R)^{v-1}\sum_{j=0}^{c-1}\binom{v-2+j}j R^{-j}\le 1 .
$$
This decreases with $v$ for fixed $c$: it is the probability of at most $c-1$ failures before the $(v-1)$st success with success probability $1-1/R$. Process every loop immediately and stop at any bridge. A contributing branch of the deterministic recursion contracts exactly $v-1$ times, ends its nonloop word in a contraction, and deletes $j\le c-1$ times. Just before the last contraction there must be at least two parallel nonloop edges. A word determines at most one branch, with $c-j$ loops in total. Thus
$$ |F_A(q)|\le r^c(1-1/R)^{-(v-1)}L_{vc} .$$

Work in an induced subgraph of the core, with root of degree $l\le D$. Each non-root vertex is still allowed degree $D$. Independently mark edges open with
$$z=R^{1-h},\quad a=1+z,\quad p=z/a,\quad u=1-a^{-R}.$$
Write $\Pr(A)$ for the probability that the entire open edge component of the root is exactly $A$. The number of edges incident with its vertices, including its boundary, is at most
$$D(v-1)+l-(v-1+c)=R(v-1)+l-c.$$
Hence $\Pr(A)\ge z^{v-1+c} a^{-R(v-1)-l+c}$. The path factors have modulus at most $r^{-h}$ each. For $0<d<1$ we obtain
$$
\frac{|w(A)|}{(1-d)^{v-1}}
\le \Pr(A)a^{l-1}B^{v-1}M_{vc},\qquad
B=\frac{a^R}{(R-1)(1-d)},\qquad M_{vc}=L_{vc}a^{1-c}.
\tag{1}
$$
Here the per-tree-edge ratio is $R^{-h}/z=1/R$, for both values of $h$.

## The discovery test

Expose all $l$ root edges first and fix their open set of size $k$. We only need $k\ge2$. Visit one open neighbor first, then run depth first, following a newly open edge to an unvisited vertex immediately, before testing another edge. Return to previously exposed root edges as necessary. Keep the order of untested edges deterministic.

At discovery each vertex other than the root is reached with one open edge. Apart from the initially exposed root edges, no other open edge to it has yet been exposed: any such earlier exposure would have discovered it immediately. Exempt vertices that have an additional pre-opened edge to the root. Each exemption accounts for a different root edge, and the very first discovery edge cannot pay for any exemption. Hence at least $v-k$ discoveries are unexempted.

At each unexempted discovery there must be another open edge among at most $R$ fresh incident edges, or the vertex will be a leaf. Under the reference process this has conditional probability at most $u$. This does **not** assert independence of a collection of future leaf tests. In an auxiliary exploration sample only up to the first new success, conditional on getting one, leaving all subsequent edges unexposed. Immediately recurse if appropriate. The unused variables are still independent Bernoulli variables because the event used for conditioning is certified by that first success. When a test is impossible the auxiliary process can terminate in failure. Each good exploration history has original probability equal to its auxiliary probability times the product of the success probabilities. That product is at most $u^{\max(0,v-k)}$. This argument also works with parallel edges.

Thus, provided $Bu\le1$, in the sum of (1) conditional on any fixed open root set we may bound the factor after $a^{l-1}$ by
$$ \sup_{v,c}\ B^{v-1} u^{\max(0,v-k)} M_{vc}. \tag{2} $$
Since $v\ge2$, one can restrict the supremum to feasible $(v,c)$. If $M_{vc}\le m$ this is at most $m\max(B,B^{k-1})$.

## Induction and small-degree constants

We bound the sum of the left side of (1) over polymers containing the root by $d$ for $l\le R$ and strictly below one for $l=D$. These suffice for nonvanishing by induction on order. In the ratio to the root-deleted partition function, remove the other vertices of each polymer from that smaller graph in a connected order starting at the deleted root. Each removal has lost at least one edge, hence the inverse deletion ratio is bounded by $1/(1-d)$. The polymer identity proves the two assertions on deletion ratios and nonvanishing, starting from the empty graph. No bound $d$ is needed at a full-degree vertex.

For $R=2$ use $d=3/10,m=1$. For $R\ge4$ take $d=2/5$ and $m=1-1/R$. Indeed $M_{v1}\le m$, $M_{v2}\le(1-1/R^2)/a=m$, and for $c\ge3$, $a^{-2}\le m$. Sum (2) over the root patterns, using $a^{l-1}p^k(1-p)^{l-k}=z^k/a$. The resulting upper bound is
$$ U_l=\frac m a\sum_{k=2}^l\binom lk z^k \max(B,B^{k-1}) .$$
It is increasing in $l$. The [rational calculation](depth.py) checks $Bu<1,U_R<d,U_D<1$ for $R=2$ and $4\le R\le8$.

For $R\ge9$, $B<2.72/[0.6(R-1)]<1$ since $a^R<\exp(1)<2.72$. In this range the maximum in $U_l$ is just $B$. Hence
$$
 U_R\le\frac{2.72\cdot0.72}{0.6(R+1)}<0.4,\qquad
 U_D\le\frac{2.72(0.72+1.72/R)}{0.6(R+1)}<1.
$$
This proves the large-degree case directly. The inequality on the exponential follows from its series through order six and a geometric upper bound on the tail.

**Degree four.** For $R=3$ take $d=3/10$. Here $B=320/189>1$, $Bu<1$, and $M_{vc}\le2/3$ for all $v,c$ by the same calculation. This gives $U_2<d$ and $U_4<1$. For $v\ge3$ one has $M_{vc}\le5/9$: substitute $v=3$ at $c=1,2,3$ and bound $c\ge4$ by $a^{-3}$.

For $l=3$ consider the three pairs of root edges. If all end at one neighbor, no larger bridgeless component can leave that neighbor, which has at most one remaining edge. The total is then at most
$$ (3R R^{-2h}+R(R+1)R^{-3h})/(1-d) < d $$
from the two- and three-parallel-edge flow factors. Otherwise at most one pair ends at one neighbor. Charge that pair $2B/3$, the other two pairs $5B/9$ each. With all three open there are at least three vertices, so charge $5B^2/9$. In this case the total is at most
$$a^{-1}\{z^2 B(2/3+10/9)+z^3B^2(5/9)\}<0.296<d.$$
This completes the proof.

## Boundary of the method

For $D=3$ and $h=2$ the current estimate would have $a=3/2$, $u=5/9$ and $Bu=5/[4(1-d)]>1$ for every $d\in(0,1)$. This obstructs the uniform bound in (2) obtained by discarding the dependence of $M_{vc}$ on both indices. It gives no counterexample to the conjecture. Arbitrary graphs with unsubdivided edges are also outside the conclusion.

## Checks

Run the following commands in this directory with Python 3.

~~~sh
python3 -B depth.py
python3 -B audit.py
~~~

The [finite constants](depth-checks.txt) are rational. The separate [small-graph audit](audit.py) expands the centered colour sum via partitions of the vertex set and checks the bounds on the coefficients of $F_A(1+r)$ for all 4,678 labelled connected bridgeless supports of degree at most four on two to five vertices. It also checks the minimum number of discovery tests in both edge orders for every root. The enumeration is a diagnostic. The argument above covers arbitrary finite sizes.
