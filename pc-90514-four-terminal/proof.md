# Four marked vertices in a weighted random forest with arbitrarily many components attached to all four

Denis Titov · Independent researcher · PC-90514

### 1. Result

Let $T=\{0,1,2,3\}$ be distinct vertices and $A=(0\leftrightarrow1)$, $B=(2\leftrightarrow3)$. Forests include all vertices, allow any number of components and have weight the product of their edge variables. Let $I_{ij}$ enumerate forests with indicators $(i,j)$ of $A,B$. With $Z$ the sum of all forest weights, set
$$
 \Gamma=Z^2\operatorname{Cov}({\bf1}_A,{\bf1}_B)
 = I_{11} I_{00}-I_{10} I_{01}.
$$

**Theorem.** Every coefficient of $\Gamma$ is nonnegative under either condition.

1. Each connected component of $G-T$ has at most four vertices.
2. There is a vertex cover of size at most five containing $T$.

In the first case, arbitrarily many components may see all four terminals, each with internal cycles allowed. In the second, a single arbitrarily large star outside $T$ and any number of isolated exterior vertices are allowed. All weights are independent. In particular this covers $K_{4,n}$ and $K_{5,n}$ with the marks in the indicated small side, including arbitrary edges within that side. Section 6 extends the pointwise conclusions to larger pieces.

The finite input used below is [Schubr, Closure correlations of matroids, edition 5, Theorem 1.5](https://doi.org/10.5281/zenodo.25029196). It gives the coefficient sign through ten vertices, by adding two formal marked edges to the graphic matroid. Such edges are deleted before sampling and closure tests become the desired connections. Parallel marked copies are allowed. The large-graph reduction below does not assume a general correlation conjecture.

### 2. Red and blue copies of a coefficient

For a fixed monomial discard absent edges. An edge used twice is in both forests. Color a singly used edge red or blue. Reject a cycle in either color. For the two terminal partitions $p,q$ (red first) the contribution is
$$
 D(p,q)={\bf1}_{0\sim_p1}{\bf1}_{0\not\sim_q1}
       \left({\bf1}_{2\sim_p3}-{\bf1}_{2\sim_q3}\right).
$$
This counts the ordered products exactly. A negative term needs **both** forests to miss a connection, hence each has at least two components.

Here are reductions for a vertex outside the core, which is $T$ in case 1 and the chosen cover in case 2.

* Contract any doubled edge with such an endpoint, in both colors. This preserves the two connection flags and is reversible for a fixed doubled edge. Loops cannot be used. Parallel edges combine by adding variables in the forest sums, so their coefficients are nonnegative multiples of the corresponding simple coefficients. A total exponent above two gives zero.
* Remove isolated exterior vertices. A degree-one exterior vertex contributes a factor two from its two possible leaf colors. At degree two, opposite colors give twice the coefficient with the vertex deleted. Equal colors give the coefficient with the two edges replaced by one singly used edge between its neighbors. Cycle tests and the flags agree after suppression.
* A doubled core edge may be retained or represented by two distinct parallel singly used edges with a factor $1/2$, since the two valid assignments give the same pair of forests.

The reductions decrease the graph or simplify parallel classes. In case 1 they never join two previously distinct exterior components, and in case 2 all edges still touch the core. We can work with simple exterior incidences of degree at least three at each exterior vertex. Edges wholly in the core are handled separately.

### 3. Terminal states and the rank budget

On a core of $b$ vertices let the rank of a partition be $b$ minus its block count. A forest in a piece determines such a partition. To multiply two pieces meeting only on the core, represent each block by any tree on its vertices. Take the union of the representatives and discard cycles. For a surviving union the new partition is the join. Indeed the actual join describes connectivity, and the cycle excess of the union is the sum of the two core ranks less the join rank, by counting vertices, edges and components. Internal components missing the core cancel in this count. Thus the rule is independent of representatives. Apply this product separately in both colors. Total rank $d$ means the sum of the two core ranks, additive on a surviving product.

For a piece having $s$ exterior vertices and $m$ singly used edges, any coloring satisfies
$$
 d=m-2s+c_R+c_B\ge m-2s,                                           \tag{1}
$$
where $c_R,c_B$ count components missing the core in the two colors, including isolated exterior vertices. This follows from the forest edge count in each color. For a negative contribution each color disconnects at least one pair in the core. Hence
$$
 d_{\rm total}\le 2(b-2).                                          \tag{2}
$$
Rank-one terms in the two-color distribution of any piece consist of a single core edge in one color and nothing in the other. By color symmetry, they equal a nonnegative linear combination of full singly used core-edge distributions. This replacement only needs the rank-one part.

### 4. Cover of size five

If necessary enlarge the cover to five vertices, treating smaller graphs by the finite input. For graphs of order above ten there are at least six exterior vertices. They form an independent set. Each of their stars contributes at least one unit in (1), and the negative budget is six. If there are more than six such vertices, or another unit is required by a core edge or a degree above three, no negative term exists.

The remaining case has exactly six three-edge stars and no core edges. Terms with any star contributing rank above one cannot be negative. Replace the rank-one terms of each star by the core edges of Section 3. The resulting sum consists of nonnegative multiples of coefficients on just five vertices. This proves case 2, with no new computer enumeration.

### 5. Four-terminal components of size at most four

Use core $T$, with budget four. Take as pieces the connected exterior components with their incidences to $T$, and individual direct terminal edges. In each piece expand the distribution of red and blue partitions into its rank-zero term and its positive-rank part. The rank-zero part is a nonnegative multiple of the identity. Consider a fixed subfamily of active (positive-rank) pieces. Five or more cannot contribute negatively. We verify the other cases, **after** deleting the rank-zero part of each active distribution.

* Zero or one active piece. At zero the score vanishes. At one this is the full coefficient on at most eight vertices since the omitted constant has zero score.
* Four active pieces. Only four rank-one choices can be negative. Their entire contribution is nonnegative by reduction to four ordinary edges on $T$.
* Three active pieces. Rank pattern $(1,1,1)$ gives the same reduction. For $(2,1,1)$ replace both rank-one parts by edges. For the rank-two part equation (1) gives $m\le2s+2$. The local check below verifies its sign against every pair of edges. All other patterns have rank at least five.
* Two active pieces. If either has $m>2s+2$, it has rank at least three. The other must then supply rank one for a negative term. Replace the latter's rank-one part by edges and keep the entire former piece. The resulting coefficients have the finite-input sign. The former piece has no rank-zero part, and all remaining terms are nonnegative by (2). Otherwise both are in the finite family below. Test their full product **truncated to ranks one through three per piece**. Any omitted active term has rank at least five. The truncation preserves more than just the $(2,2)$ contribution, which by itself can be negative.

#### Finite local check

[check.py](check.py) is the exact finite part of this proof. It uses the following enumeration.

1. For $1\le s\le4$ enumerate all connected simple internal graphs by subsets of the possible edges, up to vertex permutation. The counts are $1,1,2,6$. At each vertex of internal degree $a$ add a subset of the four terminals of size from $3-a$ through four. Discard $m>2s+2$ and fewer than two total terminal incidences. The latter cannot connect distinct terminals. One representative per terminal relabeling suffices at this stage. Internal vertices may retain redundant labels.
2. For every coloring of these at most ten edges, record the pair of partitions or discard a cycle. Project to total ranks one through three, **restore all terminal permutations**, and include each direct edge. There are 15 partitions and 148 ordered partition pairs in the projection. There are 5,628 distinct vectors, including possible zero contributions.
3. For every ordered pair of vectors sum the products of their counts times $D$ on the two joins, rejecting cycles. All 31,674,384 sums are nonnegative. For each vector restricted to rank two, further test the two direct edges in all 21 multisets, including parallel copies. All 118,188 sums are nonnegative. The checks also directly verify all multisets of three and four ordinary edges.
4. To check many integer dot products together, pack the right vectors in base $2^{24}$ by columns. Each vector has mass at most $2^{10}$, and each signed row has entries of magnitude at most $2^{10}$. Each answer is therefore of magnitude at most $2^{20}$. Adding $2^{21}$ to every digit before summing leaves all digits strictly between zero and the base, with bit 21 set precisely for a nonnegative answer. There is no transfer between digits. No floating-point calculations enter.

The recorded [output](checks.txt) includes a negative control against discarding ranks one and three. This concludes the proof of case 1.

### 6. Extensions at nonnegative real weights

For the four-terminal conclusion it suffices that **each component seeing all four terminals** has at most four vertices. Other components may have arbitrary size. For a five-vertex core containing $T$, it suffices that components outside it seeing at least four core vertices are singletons. In both statements, any edge can also be replaced by a separate two-terminal network with the same endpoints.

Indeed a two-terminal piece reduces to a positive factor times an effective edge by separating the disconnected and connected weights. Zero- and one-terminal pieces supply only a factor. For a three-terminal piece use [Kortchemski and collaborators, Theorem 1.3](https://hexagonmath.org/2612.02026v1) and [Schubr, three-terminal interface, edition 15, Sections 2, 4 and 21](https://doi.org/10.5281/zenodo.25313022). The first gives nonnegative signed defect. With the upper constraint in the second, the five terminal partition weights after normalization are reproduced by a nonnegative triangle and at most one additional star center. This is exact under gluing by the partition rule in Section 3, preserving all four flag sums up to a common positive factor. Applying the appropriate case of the theorem now gives the pointwise sign. No coefficient sign in the original variables is inferred from these real-weight replacements.

The case of general exterior components that contact all four terminals remains open in this argument.
