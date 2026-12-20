# Uniform consecutive-distance ratios in planar Bernoulli percolation

Denis Titov · Independent researcher · [PC-90507](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90507)

## 1. Claim

Use independent bond percolation on the square lattice, $x=(0,0)$, $y=(d,0)$, $d\ge1$, $q=1-p$. Write $\theta=\Pr(x\leftrightarrow\infty)$ and

$$
R_d=\tau_p(d)-\theta^2 .
$$

Then
$$
\lim_{q\downarrow0}\ \sup_{n\ge1}\left|\frac{R_{n+1}}{q^2R_n}-1\right|=0 .
\tag{1}
$$
In particular $\tau_p(n+1)<\tau_p(n)$ for **all** $n\ge1$ if $0<q\le10^{-6}$. The numerical restriction is deliberately conservative. At the other endpoint we also obtain
$$
\lim_{p\downarrow0}\ \sup_{n\ge1}\left|\frac{\tau_p(n+1)}{p\tau_p(n)}-1\right|=0 .
\tag{2}
$$
All claims concern infinite volume. Strict decrease at intermediate densities remains open here.

The distinction from a truncated two-point comparison is important. Even after subtracting the square of the infinite-cluster density there is a covariance term. We represent that term by a positive integral over two copies. This makes a shortening argument available without subtracting nearly equal contour sums.

## 2. Two kinds of witnesses

Let $F_a$ be finiteness of the open cluster of $a$, and $S_d=\Pr(x\leftrightarrow y,F_x)$. By uniqueness of the infinite open cluster,
$$
R_d=S_d+\operatorname{Cov}(1_{F_x},1_{F_y}).
\tag{3}
$$
In particular $R_d\ge p^d q^{2d+4}$ by isolating the straight open row and using nonnegativity of the covariance.

Use the dual lattice shifted by $(1/2,1/2)$. Dual bonds corresponding to closed primal bonds are called occupied. A point is in a finite primal cluster exactly when there is an occupied simple dual circuit around it. Indeed, for a finite cluster the dual edge boundary is finite and even at every vertex. Decompose it into simple circuits. The upward ray from the point meets the boundary an odd number of times. For any other point outside that cluster the parity is even, so at least one circuit separates them. Conversely an occupied separating circuit precludes connection. Thus the event in $S_d$ is equivalent to an occupied circuit enclosing both and **no** occupied circuit separating them.

For two copies independently at each bond, with probability $t$ sample a common Bernoulli variable and otherwise independent ones. A nonempty label is the set of copies in which the dual edge is occupied. Put $u=q+pt$. The weights of the labels $12,1,2,\varnothing$ are, respectively,
$$
qu,\quad q(1-u),\quad q(1-u),\quad 1-Q,\qquad Q=q(2-u).
$$
For each bond $e$ force its dual edge to have both colors. Let $J_e$ mean that erasing this edge switches $F_x$ from true to false in copy 1 and $F_y$ likewise in copy 2. Then
$$
\operatorname{Cov}(1_{F_x},1_{F_y})=pq\int_0^1 \sum_e \Pr_t^{e}(J_e)\,dt .
\tag{4}
$$
For cylinder events, differentiate the expectation of the product with respect to $t$, one bond law at a time. Conditional on the other bonds the derivative contributed by that bond is $pq$ times the product of the two occupied-minus-empty differences. Integrate from independence to identity. Approximate $F$ by the existence of a surrounding circuit inside increasing boxes. Each difference converges pointwise since both evaluations converge. The sum over marks is dominated uniformly in the box and $t$ by counting circuits around $x$ containing the mark, with a factor $q^{l-1}$ at length $l$. There are at most $4(l+1)3^{l-1}$ possible circuits at length $l$ by starting on the positive vertical ray and bounding the continuations, and $l$ choices of mark. This is summable for the small $q$ used here.

For completeness uniqueness in this regime follows by the same parity argument. For two different infinite clusters take the boundary of the first. All its dual components are finite almost surely by the path bound below, and even. A finite primal path from the first cluster to the second crosses this boundary an odd number of times. One of its dual circuits separates the two endpoints, contradicting that both can reach infinity. This justifies (3) without any general uniqueness input.

### Component sums

Call a finite connected nonempty dual edge set an animal, with connectivity through shared vertices. Let $m$ count its edges and $b$ the other lattice edges incident to at least one of its vertices. Use two positive sums.

* In the first, take every animal with a surrounding circuit for both points and no separating circuit in the animal. Its weight is $q^m(1-q)^b$.
* In the second take each animal with a marked edge and nonempty labels, the mark forced to $12$. Test $J_e$ with only the animal present. Multiply the ordinary edge weights, $(1-Q)^b$ and the factor $pq$, and integrate over $t$ as in (4). Sum over all placements of the mark and all labels passing the test.

Write $W_d$ for the sum of the two. These are weights of **whole components**, with unused bonds integrated out. Occupied components of either kind are finite almost surely for $3(2q)<1$, by the path count, also with one forced edge. A circuit through the mark in either copy lies wholly in that component. Thus
$$
(1-\epsilon_q)W_d\le R_d\le W_d,\qquad
\epsilon_q=2\sum_{l\ge4}4(l+1)3^{l-1}(2q)^l .
\tag{5}
$$
For the upper bound take any witnessing component for the first event, and the component of the mark for the second. For the lower bound forbid, among the remaining bonds, any circuit of the union surrounding either site. Conditional on the specified component these remaining bonds are independent, and the displayed union bound applies. A circuit cannot use two distinct components. The restricted first events now count a configuration at most once, since a second qualifying component would be forbidden. The second events already use a unique component for each mark. This proves (5) uniformly, with $\epsilon_q=O(q^4)$.

## 3. Cutting a column

Each animal in these sums has at least two horizontal edges across each line $X=j$, $0\le j\le d$, and at least two vertical edges. In the first sum take an enclosing circuit. In the second take the two surrounding circuits through the mark. Their horizontal projections overlap, and together cover $[0,d]$. Any integer line meeting one of those projections crosses that circuit at least twice. There are vertical edges at both global extremes of the chosen circuit union, outside $[0,d]$.

Put $s=m-2d-4\ge0$. Call $i\in\{0,\ldots,d-1\}$ clean if lines $i,i+1$ have exactly two crossings each and there is no vertical animal edge in the column $X=i+1/2$. At most $2s$ indices are unclean. An excess crossing costs at most two indices, a vertical edge in an internal column at most one, and the two required extreme vertical edges cost none.

At a clean index a witnessing circuit crossing line $i$ must continue straight across line $i+1$. Thus the entire intermediate column consists of just two degree-two vertices on straight tracks. Delete this column, replacing each two-edge track by a single edge and translating the right half left one step. For a colored track use the intersection of its labels. Both intersections are nonempty as the witnessing circuit uses both tracks. If the mark lies on a track, both required circuits traverse the track, so the other bond on it has both colors. Mark the shortened edge.

This is suppression of bivalent vertices in the underlying embedded graph. Monochromatic simple cycles correspond exactly, including those avoiding the mark. Containment is preserved by ray parity. A cycle crosses the upward rays at $i$ and $i+1$ at the same heights, and the shortened cycle has the same crossings at $i$. All other ray crossings translate unchanged. Hence the tests hold at separation $d-1$, even when $i=0$ or $i+1=d$.

The unlabelled inverse is unique at fixed $i$. The boundary count cannot increase on shortening. Indeed $b=4v-2m-h$ for $v$ vertices and $h$ omitted lattice edges between those vertices. Two vertices and two edges disappear. At most four omitted edges can be lost by removal of the two bivalent vertices, and every other old adjacency remains. This proves $b'\le b$. New omitted adjacencies may arise, so there is no assertion here that the decrease is at most four. The insertion estimate in Section 5 starts at a clean index of the shorter shape.

For a fixed shortened singleton label the total weight of pairs with that intersection is at most $2Q$ times the shorter weight, since the exact singleton must occur at least once. For a double label the factor is $qu$. For a marked output edge the two possible mark locations together cost $2qu$. The one-copy factor is $q$ per track. Thus, at any fixed index, all preimages together cost at most $16q^2$ times the shortened weight. This comparison holds before integration.

## 4. Uniform tails and a numerical range

At a fixed dual vertex one can explore a connected $m$-edge set by testing previously untested incident bonds in a fixed order. There are at most $4+3m$ tests (only discovery of a new vertex adds tests). In fact the last affirmative test is at position at most $3m+1$: before it only $m-1$ affirmative tests have occurred. Pad by negative answers to that position. Hence at most $\binom{3m+1}{m}\le 2(27/4)^m$ codes suffice, by the binomial theorem at argument $1/2$. An edge crossing the positive ray from $x$ can be rooted at one of at most $m+1$ heights, since a surrounding circuit crosses below as well. The marked sum costs at most $m(2q)^m$ per shape, including $pq$, and the other at most $q^m$. Consequently the total weight at size $m$ is at most $8m^2(14q)^m$.

For $d\ge2$ and $s<0.49d$, average the comparison in Section 3 over the at least $d/50$ clean indices per animal. This part costs at most $800q^2W_{d-1}$. For the rest put $m_0=\lceil2.49d+4\rceil\le5d$. When $q\le10^{-6}$ the size bound sums from $m_0$ to at most twice its first term. Dividing by $R_{d-1}\ge p^{d-1}q^{2d+2}$ bounds the tail ratio by
$$
400\cdot14^4 q^2 d^2 \left(\frac{14^2(14q)^{0.49}}{p}\right)^d
\le 400\cdot14^4 q^2 d^2(0.85)^d < 0.01 .
$$
The last inequality even holds after summing the displayed majorant over $d\ge1$. Since $\epsilon_q<1/2$, this proves the explicit strict decrease using (5). More generally, for any fixed $0<\delta<0.49$, the part $s\ge\delta d$ is $o(q^2W_{d-1})$ as $q\downarrow0$, uniformly for $d\ge2$. Replace $0.49$ by $\delta$ and the base tends to zero. By the same division using $p^d q^{2d+4}$ it is also $o(W_d)$.

## 5. Sharp high-density ratio

Group the crossing lines $0,\ldots,d$ into intervals by joining consecutive lines exactly at clean indices. There are at most $2s+1$ intervals. Each interval of length $l\ge2$ consists of two straight tracks of $l$ bonds each, with all intermediate vertices bivalent. At most $5s+4$ bonds are off these tracks, by subtracting two crossings per line except for at most $2s+1$ singleton intervals.

For a fixed support and mark, group labels by the intersection along each track and by the exact colors off the tracks. The tests are constant within groups since every circuit using a track traverses all of it. Each track is required by at least one witnessing circuit. Its summed unnormalized weight is
$$
q^l u^l\quad\text{for both},\qquad
q^l(1-u^l)\quad\text{for each specified singleton}.
\tag{6}
$$
A track with the mark has weight $(qu)^{l-1}$ for its fixed mark position. The uncolored weight is $q^l$.

### Upper ratio

Fix an integer $K\ge2$. For $s<\delta d$ keep clean indices in intervals of length at least $K$, losing at most $2s+K(2s+1)$ of the $d$ indices. Exclude also indices whose two lines include the mark, losing at most two more. For each fixed retained index the preimage support and mark are uniquely determined from the shorter ones. On a track of original length $l$ the ratio of weights is at most $q l/(l-1)$, by (6) and
$(1-u^l)/(1-u^{l-1})\le l/(l-1)$.
The estimate holds also for a mark elsewhere on the same track. In the shorter animal use the images of exactly these tracks for grouping, even if part of longer stretches. The surviving internal vertices remain bivalent. Outside them weights agree except for the favorable boundary factor. Thus preimages at a fixed index cost at most $q^2(K/(K-1))^2 W_{d-1}$. Summing over indices, dividing by the minimum number retained and using the tail from Section 4 gives along $q\downarrow0,\ d\to\infty$
$$
\limsup\frac{W_d}{q^2 W_{d-1}}
\le \frac{(K/(K-1))^2}{1-(2+2K)\delta}
$$
for sufficiently small fixed $\delta$. Send $\delta$ to zero and then $K$ to infinity.

### Lower ratio

Start at distance $n=d-1$. For each clean index $i=0,\ldots,n-1$ subdivide the two crossings at line $i$, translating the right side one step. Skip a line carrying the mark. Shortening at that index recovers the old support and mark. The new column vertices have degree two and the index is clean in the enlarged graph. Every old omitted adjacency persists: the only possible losses would cross line $i$, but the column just to its right has only the two track vertices and their two left edges are already present. Thus $0\le b_{\rm new}-b\le4$, with boundary factor ratio at least $(1-2q)^4$.

Extend each track maintaining exactly its old intersection. This gives valid witnesses by cycle correspondence. Distinct groups at fixed index have disjoint images, since the old support determines the track partition and the intersection can be read on the extended track. Each singleton track gains a factor at least $q$ and a double track (including one marked elsewhere) gains $qu$. Relative to $q^2(1-2q)^4$ the loss is at most $1-u$ per extended double track. Uncolored witnesses incur no such loss.

Denote by $r$ the total number of ordinary bonds on double tracks plus double bonds off the tracks, excluding the mark. Let $a$ count singleton factors, one per singleton track or off-track singleton bond. Then $a\le 2(2s+1)+5s+4=9s+6$. In variable $u$ this group's weight in the integral is proportional to
$$
u^r(1-u)^a H(u)\,du,\qquad q\le u\le1,
$$
where $H$ is nonnegative nondecreasing. The remaining factors are powers of $1-2q+qu$ and geometric sums from $1-u^l$. Relative to the beta density on $[0,1]$ this is an increasing tilt including the cutoff. The weighted mean of $1-u$ is at most $(a+1)/(r+a+2)$ by the covariance sign for oppositely monotone functions. Across insertion positions the double tracks are charged at most $r+1$ times in total, by counting their edges. Thus the integrated loss in units of the group weight is at most $a+1$.

There are at least $n-2s-1$ available positions. The total extension weight, summed over positions, is at least the old weight times
$$
q^2(1-2q)^4(n-11s-8).
$$
Each position separately contributes at most $W_{n+1}$. Restricting to $s<\delta n$ and using Section 4 gives $\liminf W_{n+1}/(q^2W_n)\ge1-11\delta$ along $q\downarrow0$, $n\to\infty$. Let $\delta\downarrow0$.

### Bounded distances

For fixed $d$ the unique shape with $s=0$ is the one-row rectangle. The two extreme vertical edges are its only vertical edges, so there can be just one circuit, at height one, enclosing both points. Its length is $m=2d+4$. The first weight is asymptotic to $q^m$. Each mark requires all other edges double, so the second weight divided by $q^m$ tends to $m\int_0^1 t^{m-1}dt=1$. Larger animals contribute $O_d(q^{m+1})$. Thus $W_d\sim 2q^{2d+4}$. Combined with the diverging-distance argument and (5) this proves (1), since every sequence of distances has a constant or diverging subsequence.

## 6. Low density

For $p<1/3$ the open cluster at $x$ is almost surely finite by counting paths. Sum its exact probabilities $p^m(1-p)^b$ over connected primal edge sets containing $x,y$, using the same boundary convention. Here $s=m-d\ge0$. There is at least one horizontal crossing per gap between successive columns $0,\ldots,d$. At least $d-1-2s$ internal columns have no vertical bond and unique crossings on both sides. Each such column is one straight bivalent vertex because an open path joins the two sites. Suppress it and translate to shorten. At fixed column the inverse is unique. At most two omitted adjacencies disappear and the boundary cannot increase. The cost ratio is at most $p$.

Conversely subdivide the unique bond immediately to the left of such a good column and translate the right side. At most two boundary bonds are added, by the same omitted-adjacency count. The ratio is at least $p(1-p)^2$, and the map is injective at a specified position. For any fixed $\delta>0$, the total weight of $s\ge\delta d$ is $o(p^d)$ uniformly as $p\downarrow0$: the rooted count gives a geometric tail bounded by $4(7p)^{(1+\delta)d}$ for small $p$. Since $\tau_p(d)\ge p^d$, summing both maps over positions as above bounds the limiting ratios along $p\downarrow0,\ n\to\infty$ between $1-2\delta$ and $1/(1-2\delta)$ for $0<\delta<1/2$. At bounded distances the unique shortest path gives $\tau_p(d)\sim p^d$. This proves (2).

See [scope and tests](review.md) for comparisons and limitations.
