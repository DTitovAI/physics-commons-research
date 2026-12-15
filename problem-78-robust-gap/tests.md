# Exact moment tests used in the stability argument

Reproduced from Sections 2 and 3 of the [earlier support-gap proof by Denis Titov](https://github.com/DTitovAI/physics-commons-research/blob/9aff21c9753200bcf118837abf4086bfd31639b3/problem-78-gap/proof.md). In these two sections the hypotheses are **exact** four-wise uniformity in units of 1/512. The current [proof](proof.md) reuses the pointwise polynomials, their ideal integrals and the finite separations. It supplies separate estimates for the truncated, perturbed case.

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

