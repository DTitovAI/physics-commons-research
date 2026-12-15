# A support gap for four-wise uniform distributions on eight ququarts

Denis Titov · Independent researcher

## 1. Statement

Consider **any** probability on eight four-letter sites uniform on every four sites. In units of $1/512$ write its weights as $p_x$. Write $S$ for the positive support and $U$ for the words with nonintegral $p_x$.

**Gap theorem.** Either the law is flat on exactly 512 words or $|S|\ge544$. In the latter case at least three sites have at least three symbols occurring in $U$. In either case a triple of fixed symbols with exactly eight extensions has eight weights equal to one. The five equal-symbol matchings on those extensions form a connected nonbipartite multigraph.

**Quantum consequence.** In any local orthonormal product basis, the probabilities of a hypothetical AME(8,4) obey these hypotheses. For this application the 512 alternative is excluded by the distance-four array theorem of Bo Chen [#794](https://github.com/OpenRSI-Foundation/physics-commons/issues/794). Section 6 supplies the distance step directly. Thus at least **544 complex coefficients** must be nonzero. The previous combined support bound was 516. The gap theorem above is independent of the array enumeration. No phase restriction, linearity or stabilizer hypothesis enters that theorem. This is a restriction on product-basis support, with no conclusion about existence at 544 or larger supports or about tensor rank.

## 2. Moment tests

Every bin obtained by fixing four letters has mass 2. Expectations of polynomials in single-site indicators of degree at most four agree with the uniform law. We use integrated mass, hence multiply expectations by 512.

Two elementary tests from [#364](https://github.com/OpenRSI-Foundation/physics-commons/issues/364) are included explicitly. For the number $j$ of matches to a fixed word use $g(j)=j(j-1)(j-3)(j-4)$, nonnegative on the integer range. The uniform binomial expectation times $512/g(8)$ is $7/5$. Thus every weight is at most $7/5$ and every four-site bin has at least two words.

For two words differing in $d=1,2$ places, count matches $i$ in the common positions, and matches $j,k$ to the respective words in the remaining positions. Put

$$
P=(1-j-k)\left[\binom i2-3\binom i3\right]+6\binom i4
+\mathbf1_{d=2}\left[ijk+\binom i2\left(\binom j2+\binom k2-jk\right)\right].
$$

On all triples of possible counts, $P$ dominates the indicator of the two words times 210 or 150 respectively. Its integrated mass is 336 or 276. Thus their combined mass is at most $8/5$ or $46/25$, strictly below 2. In particular, two words alone filling a bin have distance at least three.

We also use the following box bounds. Fix $a$ letters, then require membership in a prescribed set of $w$ symbols at each of $n$ other sites. In the table the polynomial $\sum c_j\binom Kj/D$ majorizes the indicator $K=n$ for integer $0\le K\le n$, where $K$ counts successful membership tests. Each entry gives one polynomial in binomial coordinates.

| $a$ | $n$ | $w$ | $c$ starting at degree zero | $D$ | mass cap |
|---|---|---|---|---|---|
|0|8|2|5, −4, 3, −2, 1|15|64/5|
|0|6|2|1, −1, 1, −1, 1|5|96/5|
|1|7|2|0, 3, −4, 3|42|8|
|2|6|2|3, −2, 1|6|4|
|2|6|3|6, −3, 1|3|10|

Multiply by the indicator of the fixed letters. The resulting degree is at most four and the integral equals $512\cdot4^{-a}\sum c_j\binom nj(w/4)^j/D$. Smaller alphabets can always be enlarged. All pointwise and mass evaluations in this section are checked by the caps routine in [check.py](check.py).

## 3. An eight-word triple fibre is rigid

Fix three symbols and suppose exactly eight words extend them. In each of the five remaining columns each symbol occurs twice by the two-word minimum. Pair the equal symbols, independently in each column. The result is a loopless multigraph of degree five. Every edge joins two weights summing to 2. Multiplicity at least three would mean that this pair agrees on at least six sites, impossible by Section 2. Every component therefore has at least four vertices and even size. A bipartite component needs at least three vertices on each side. Thus if there is a bipartite component the entire graph is bipartite of size four plus four.

We exclude this case by the finite lemma below. In any nonbipartite component alternating weights must both equal one. For clarity, **connectivity is not needed for this last inference**. A disconnected graph would have two four-vertex components. In each, each column uses two distinct symbols, disjoint from the other component's symbols. On four vertices the three possible perfect matchings must have multiplicities 2,2,1, by the edge cap. Here is a direct check. Each component has mass four by summing the two pairs of one column.

For those four words let $I$ count matches to the three fixed letters and $K$ memberships in the two symbols of their component at each remaining site. The polynomial
$$
\big[\binom I2(3-2K+\binom K2)+\binom I3(6K-9)\big]/30
$$
is nonnegative and at least one at $(3,5)$. At $I=3$ it equals $\binom K2/10$. Its uniform integral in our units is $16/5$, below the required four. This argument handles any box with three fixed symbols and five binary alphabets. It proves connectivity here.

### Finite lemma excluding the bipartite case

Name the vertices on each side from 0 to 3. Relabel each column separately so that the left words are the four constant suffixes. Each right column is then a permutation, recording the symbol at each right vertex. Order the columns as desired and choose the right vertex order so one permutation is the identity. No symbol occurs over twice at the same right vertex. There are 2,294 normalized multisets of columns satisfying these requirements. We only need to cover them by actual relabellings from 37 witnesses. They need not be inequivalent for the argument.

For each representative use the following basis, where $i$ counts matches to the fixed triple and $y$ is the five-letter suffix.

$$
H_{a,T,z}(i,y)=\binom ia\,\mathbf1_{y_T=z},
\quad 0\le a\le3,\quad |T|=4-a.
$$

Each basis element has integrated mass $2\binom3a$. In [separating.json](separating.json) each record gives a sorted five-tuple of zero-based lexicographic permutation numbers and a sparse integer linear combination $H$. Order the 2,100 entries by $a$, then the increasing list $T$ in lexicographic order, then the base-four integer of $z$ with the first listed coordinate least significant. Read the five permutation numbers in reverse for the actual suffix coordinate order, a convention from the search.

Write $L,R$ for the two sets of four suffixes. On the connected bipartite graph their weights are respectively $r$ and $2-r$ for some $0<r<2$. For the supplied combination, both programs verify

* $H(i,y)\ge0$ for $i=0,1,2$ and every suffix.
* Its known integrated mass is strictly less than **both** $2\sum_{y\in L}H(3,y)$ and $2\sum_{y\in R}H(3,y)$.

These endpoint sums interpolate to the contribution of the fixed fibre alone, a contradiction. There is no assumption of equal weights between sides. The first program covers the normalized list by independent permutations of both vertex sets, exchanging sides by inversion and allowing column permutations. [second.py](second.py) instead builds isomorphism classes one column at a time, expands the indicators on free sites and integrates by summing the uniform cube. Pruning equivalent partial tuples is sound since each transformation bijects the sets of allowed next columns. Both verifications use integers only. The programs check 113,664 nonnegativities and 74 strict endpoint inequalities per complete pass.

## 4. How excess propagates

For a pattern $t$ on $s\le4$ sites let $e_t$ be the number of words extending it, minus its mass $2\cdot4^{4-s}$. These integers are nonnegative by summing over four-site bins. Let $v_t$ and $M_t$ count and weigh **only** the words of $U$ extending it. Since the only possible positive integral weight is one,

$$
e_t=v_t-M_t.
$$

In particular $M_t$ is integral. Excess, count and mass all add under any one-coordinate refinement. Whenever $s\le3$, presence of a word in $U$ forces positive excess by Section 3 and summation. Conversely positive excess always implies such presence.

**Projection bound.** If $v_t>0$, then $v_t\ge2^{5-s}$ and $M_t\ge2^{4-s}$. Indeed, among the remaining coordinates take a smallest set of size $k$ on which some marginal of these restricted weights is nonintegral. Such a set exists by examining single words, and $k\ge5-s$. In the resulting table every line sums to an integer. Each line containing one nonintegral cell contains a second. The nonintegral cells thus number at least $2^k$, by slicing at one coordinate and inducting in each nonempty slice. Projecting away one coordinate, their image has at least $2^{k-1}$ patterns by the same slicing bound on one nonempty slice. Each such projected pattern has positive integral mass. This proves the claim.

**Triple with excess one.** We claim $M_t\ge4$. Otherwise $v_t=M_t+1\le4$. In every remaining column, each symbol occurring on these words occurs at least twice by integrality of its restricted mass. Two or three words would therefore be identical. With four words, the total restricted mass is 3, so no constant column is possible by the bin cap of 2. Each column splits the four as two plus two of masses 1 and 2. Hence exactly one word is heavier than one and it belongs to every mass-two pair. Each partner can repeat in at most two columns by Section 2. All three partners are necessary over five columns, so all three weights are the same. Two of them sum to one. This forces heavy weight $3/2$, impossible.

**Any active pattern on two sites has excess at least four.** Here and below active means extended by a word of $U$. Suppose a pair has positive excess at most three. In each other column there are at most three active letters since each child triple costs at least one. Hence $M_t\le10$ by the ternary box bound. If some column uses three, each child has excess one, costing mass at least $3\cdot4=12$. Thus all columns use at most two, giving $M_t\le4$ by the binary bound. But then $v_t\le7$, contradicting the projection bound.

## 5. The last step from pairs to all eight sites

Each active single letter costs at least eight excess units. Indeed with fewer it would have at most one active continuation at each other site by the pair bound, impossible for a nonintegral weight of integral total mass.

Call an active letter **small** if its excess is below 12. In its slice every other site uses at most two active letters, so its restricted mass is at most 8. By projection the mass is exactly 8. Each other site uses exactly two active letters there, each of mass 4, by the two-fixed-site binary cap. Given either such continuation, every third site still uses both letters, each of mass 2. To see this, one letter would put mass 4 in a box fixing three letters and using at most two symbols in each remaining position. The $16/5$ bound in Section 3 precludes this. Each nonempty triple then has mass at least 2 by projection and the sum is 4.

Assume $U$ is nonempty. At least three sites use three or more active symbols. Otherwise the total restricted mass fits inside six binary tests, of cap $96/5$. Any site with three active letters already needs mass at least 24 by projection. With all sites binary, the cap is $64/5$ and the projection lower bound is 16.

Now suppose the total excess is below 32. Each of these three sites uses exactly three active letters. At most one of its letters can cost 12 or more, since $12+12+8=32$. Choose a small letter $a$ at the first site. On each of the other two sites its slice sees two letters, at least one of which is small. Choose such letters $b,c$ respectively.

The three slices inside $U$ have mass 8 each. The pairs $ab,ac$ have mass 4, and $abc$ has mass 2, by the properties just proved in the $a$ slice. Hence $bc$ occurs and also has mass 4. All three slices together fit inside **one binary box**. At each site other than the first two, the common $ab$ slice uses both symbols of each of the $a,b$ slices, forcing agreement of their two-symbol sets. Apply this also to $ac$ and $bc$. At the sites of the chosen letters the other two slices agree in the same way and include the chosen letter. Inclusion-exclusion now requires mass

$$
3\cdot8-3\cdot4+2=14>64/5,
$$

which is impossible. The total excess is therefore at least 32. If $U$ is empty instead, every positive weight equals one and the support has size 512. No restriction on the number of distinct nonintegral weights was used. This proves the gap theorem.

## 6. Invoking the array obstruction only at equality

If the support has size 512, every four-site bin has exactly two entries. Distances one and two are excluded by Section 2. Suppose two words differ on just three sites, with respective triples $a,b$ and a common suffix. In the eight-word $a$ fibre, any suffix $v$ with a companion $(b,v)$ propagates that companion across each matching. Indeed if $v,w$ agree in column $j$, the balanced flattening with row sites the triple and $j$ has the row for $a$ supported on exactly the two columns indexed by the remaining parts of $v,w$. They are distinct. The corresponding row for $b$ shares the first column, so by row orthogonality must share the second. Furthermore the ratios of the $b$ amplitudes to the $a$ amplitudes have opposite phases at $v,w$. This is impossible on the connected nonbipartite graph of Section 3. Orthogonality holds for all these flattenings by the AME condition.

The words would consequently be a distance-at-least-four orthogonal array of index two. We use Chen's finite exclusion of this array as an external lemma. The modern corollary uses that post-freeze result. The gap theorem excludes 513 through 543 without that input and without any AME phase conditions.
