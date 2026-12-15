# No reduced, fully incident Klein-bottle facet through eight parties

Denis Titov · Independent researcher

## Statement and conventions

Use $K=N+1$ terminals including the purifier. A term is a nontrivial unordered bipartition (cut) of those terminals. Combine repeated copies, identify complements and remove cancellations. Write the inequality as the sum of the left entropies with positive coefficients minus the sum of the right entropies with positive coefficients, required to be nonnegative. The two supports are disjoint.

**Theorem.** For $5\le N\le8$, at most 26 distinct left cuts and the disk-map rules below, no non-subadditivity facet admits even one Klein-bottle map. The weights may be arbitrary positive reals. Any number of right cuts crossing every left cut may be included, all simultaneously. There is no restriction on the sizes of the exchanged blocks or the number of large faces.

This is a finite, computer-assisted exclusion. The existence target asks for every legal choice of cycles to give a Klein bottle. A successful tessellation must exist, so absence of even one is sufficient for exclusion. We have no exclusion for $9\le N\le11$ in general. We do not test singular links, repeated labels as separate cells, padded expressions with cancellations or a relaxed rule allowing a compatible incidence to be omitted.

The precise hypotheses are as follows.

1. Each left cut gives one disk face. A right cut defines an active vertex if it is compatible with any left cut. Full incidence means it occurs exactly once on each compatible face, and nowhere else. Two cuts cross when all four intersections of their shores are nonempty. Otherwise they are compatible. Inactive cuts are allowed on the right only.
2. Each face boundary is a simple cycle of corners. Each vertex link is one cycle. Each edge belongs to two distinct crossing faces. Its endpoints are the two cuts represented by opposite quadrants of their intersection table, the conditional mutual information (CMI) rule. The same pair of vertices may be joined more than once under different face pairs. No assumption of elementary exchanges is made.
3. The surface is connected, closed, nonorientable and has Euler characteristic zero. There is no extra assumption that the terminals have distinct membership words.

These are the reduced full-incidence rules used here. A canonical map meeting them suffices for the theorem. The proof never needs a contraction map and does not enumerate candidate graph entropy vectors for the saturation rank.

## 1. Consequences of validity and facetness

We use [superbalance](https://arxiv.org/abs/2002.04558), in the form that a facet other than a subadditivity facet vanishes on every elementary Bell pair. Subadditivity itself has too few active vertices for the map. For each terminal pair $i,j$, the **signed** sum of all coefficients on terms separating them must be zero. Independently, the signed evaluation on a graph star must be nonnegative by [graph validity](https://arxiv.org/abs/1505.07839).

For compatible distinct cuts exactly one of the two shores of the vertex is a proper subset of a shore of the face. The CMI edge realizes that shore as a quadrant for both incident faces. Propagation around the connected link gives the same raw set $U$ in every incident face. The endpoints on each face alternate between shores.

**Coverage.** In a left face $A\mid B$ with both shore sizes at least two, the raw sets lying in $A$ cover $A$. For $p\in A$ use a star with unit leaves in $B$, weight $|B|-2$ at $p$ and all other weights zero. If $t$ counts the members of $B$ separated from $p$, its cut value is
$$
 \min(t,2|B|-2-t)=t-2\,{\bf 1}_{t=|B|}.
$$
The linear term cancels by the Bell identities. The displayed left face contributes to the indicator, so some right cut also separates $p$ from all of $B$. The shore containing $p$ is properly inside $A$, by disjoint supports. The cut is therefore active and gives the required corner. The same holds on $B$.

**Local support tests.** Restrict all terms to three terminals. The three signed singleton-split sums vanish by the three Bell equations. Each occurring split must occur with both signs. On four terminals, the six Bell equations say the three signed two-against-two sums have a common value $x$ and all four signed singleton sums are $-x$. Indeed adding the equations on each perfect matching cancels the singleton dependence when two matchings are compared. Then every pair of singleton sums adds to $-2x$. A unit four-leaf star gives $2x\ge0$. Thus a two-against-two split on the right requires a left provider, and a singleton split on the left requires a right provider. Here a provider is any term inducing that split, with the required sign.

## 2. Size bounds and starting configurations

Write $F,V,E$ for the face, active vertex and edge counts. Face lengths are even and at least four, so both shores have size at least two. Vertex degrees are at least three. A degree-two vertex would need two edges on the same pair of faces meeting there. Each of their two possible diagonals has distinct endpoints disjoint from the other diagonal, and repeating one diagonal at a face would violate the simple boundary rule. Thus
$$
 E=F+V,\qquad F\le V\le2F,\qquad E\le3F.
$$
A raw singleton lies on every face. For $s$ such singletons,
$$
 2F=\sum_v(\deg v-2)\ge s(F-2)+V-s\ge F+s(F-3).
$$
If $F\ge7$ this forces $s\le1$. A two-terminal shore would require two distinct singleton corners, so both shores now have size at least three. Consequently each raw set has size at most $K-4$ for $F\ge7$, or at most $K-3$ in the small pass.

The search uses two ranges $1\!:\!6$ and $7\!:\!26$ for $F$. In each range there are two root types.

* If a square occurs, choose one such face. Place the smaller shore first (either if tied). On each shore the two corners form a cover by distinct proper nonempty subsets. Up to terminal relabeling this is specified by the two positive sizes of the sets of omitted terminals, whose sum is at most the shore size. The remaining terminals lie in both corners. The two sizes can be sorted independently on each shore, because the dihedral group of the alternating square allows either pair of opposite corners to be swapped independently. The root loop takes all such sizes.
* Otherwise every face has length at least six, whence $E\ge3F$. Equality is necessary, so all faces are hexagons and every vertex is trivalent. Choose a vertex $U$. The three incident shores containing it are $U\cup X_i$ where the $X_i$ are nonempty and pairwise disjoint. This follows from the quadrant rule because each pair of faces is consecutive at the vertex. Sort these three sizes up to the dihedral symmetries of its link, reserving any number of unused terminals. These sizes and $|U|$ give all seeds up to permutation.

## 3. Complete growth by open corners

In a face $A\mid B$ at $U\subsetneq A$, let the other endpoint of an edge be $W\subsetneq B$, nonempty. The neighboring face is uniquely forced by the four quadrants,
$$
 (U\cup (B\setminus W))\ \mid\ ((A\setminus U)\cup W).
$$
This determines all edges of a square seed. At a trivalent seed the opposite endpoint for two shores through $U$ is the complement of their union.

[search.cpp](search.cpp) stores cuts, raw sets and the edge list at each corner. A corner is an incident face and vertex pair. Each edge is inserted at its four corners. A corner already carrying one edge must receive exactly one more. Choose such a corner and try each permitted $W$ by the formula above. Choosing a corner with the fewest surviving options only changes traversal order. Any permutation within a class of terminals with identical membership words preserves the partial state. Retain the first requested number of terminals in each class. Every discarded choice of $W$ is carried to a retained one by such a permutation, including its forced other face.

A cycle just closed in a boundary or link cannot later acquire another incidence. We require it to include all currently forced incidences and bar further ones. At each closed face we check coverage and alternation, which is built into the edge rule. A completed map cannot require an unvisited extension after all open corners disappear. Any edge adjacent to a visited edge along a boundary or vertex link is then already present. Connectivity and the single-cycle requirements propagate this to the whole map. The terminal tests require all cycles closed, connected face adjacency and zero Euler characteristic. Traversing each face in either direction gives a sign on each edge. Orientability is exactly consistency of choosing face signs to make the two directions opposite on each edge. The inconsistent case is nonorientable and hence, for a connected closed surface of Euler characteristic zero, a Klein bottle.

The following rejection tests are necessary conditions, so they cannot prune an admissible completion.

* The sets of remaining labels exclude repeats, complements and incidences incompatible with the raw orientation already fixed or with a closed cycle. When the smaller of the two current shore counts on a face is deficient, there must be enough available raw sets on that shore to reach at least two and match the larger count. The test is applied on both shores.
* If $v$ active vertices are present, let $P$ be the sum over existing faces of the larger current shore count (at least two for this estimate) minus two per face. Let $Q$ sum lower bounds on vertex degrees minus two per existing vertex. Use current forced incidence counts, at least three for ordinary vertices and at least the current or required minimum face count for a singleton. Then $P\le V-F$ and $Q\le2F-(V-v)$ since each future vertex contributes at least one. Thus $P\le F$, $Q\le2F$ and $P+Q-v\le F$. These tests use the upper end of the active range for $F$.
* For each unsatisfied triple or four-terminal implication of Section 1, the corresponding sign must have an available provider. For right providers the program allows active sets **or any cut crossing all current faces**, independently for each demand. For left providers a greedy packing of pairwise disjoint choice sets lower-bounds the number of new faces needed. With one face remaining, intersect all such demands. No conclusion is drawn from failure to find a good packing.

The largest pass can be split into jobs by numbering the calls at exactly nine edges in deterministic order and assigning residues modulo the number of jobs. Each step adds one edge. Each seed begins below nine edges. The prefixes are repeated and each deeper subtree belongs to exactly one job. Neither pruning nor the order of options depends on previous output.


## 4. Integer contradictions for all weights

After growth, only the two sets of cut labels matter. A permutation, possibly followed by taking complementary representatives, preserves all tests. [perm.py](perm.py) partitions terminals by the multiset of pairs of Hamming distances to the other terminals in the two supports. It uses only explicit permutations and literal equality after relabeling. The fallback for a large partition may retain duplicate isomorphism types. The counts are counts of records and representatives, not an assertion of isomorphism classification.

For a terminal subset $M$ of size two or four define
$$
 s_M(f)=\min(|M\cap f|,|M\setminus f|).
$$
For two terminals this is a Bell evaluation. For four it is a unit star. A row is an integer linear combination $L(f)=\sum_M c_M s_M(f)$ with unrestricted pair coefficients and nonpositive four-star coefficients. If a facet as above exists, its signed evaluation on this combination must be **nonpositive**. For each representative [check.py](check.py) instead verifies all of the following.

* $L(f)\ge0$ on every required left cut and $L(v)\le0$ on every active right cut.
* At least one of these forced inequalities is strict.
* $L(t)\le0$ for **every** cut $t$ crossing all left cuts, by direct enumeration.

The signed evaluation is therefore **positive** for every choice of positive weights on the required terms and any nonnegative weights on the optional terms. This is the contradiction. The same row handles every subset of optional terms, with no bound on how many can be used. [dual.py](dual.py) was used to find rows only. All sign checks and all set comparisons in the verifier use integer arithmetic.

The full runs give the following counts, using the encoding where bit $i$ is terminal $i$ and a cut is represented by its smaller unsigned mask.

| Physical parties | Terminals | Rooted support records after literal deduplication | Representatives | Pair rows | Rows also using four-stars |
|---:|---:|---:|---:|---:|---:|
| 5 | 6 | 0 | 0 | 0 | 0 |
| 6 | 7 | 0 | 0 | 0 | 0 |
| 7 | 8 | 628 | 40 | 17 | 23 |
| 8 | 9 | 71,926 | 1,293 | 116 | 1,177 |

The counts refer to supports surviving the necessary tests above. They do not count all topological maps. The integer checks include 806 and 56,957 optional columns respectively, counted per representative. This proves the finite theorem subject to the reproducible enumeration. See [instructions](README.md) for a clean run.

## 5. A deletion constraint at any terminal count

Here is a separate structural consequence of coverage. It has no face cap. Suppose deleting a terminal $t$ (including the purifier) and combining complementary cuts makes every coefficient vanish. Each remaining nontrivial cut has exactly two extensions before deletion. Hence every occupied pair consists of one left and one right extension with equal weights. They are nested. Write $B_i$ for the raw right shore of such a pair, so its associated left shore is $B_i\cup\{t\}$. No $B_i$ contains $t$. Each paired right cut is active.

The only additional cut that can disappear on deletion is the singleton of $t$. It cannot be left, and it must occur on the right to cover $t$ in a left shore. Thus $V=F+1$. On face $i$ the corners on the shore opposite $t$ are exactly the $B_j$ disjoint from $B_i$. Indeed no $B_j$ can equal the entire opposite shore, since different pairs define different cuts after deletion. Full incidence and alternation yield
$$
 E=\sum_i |\partial f_i|/2=\sum_i \#\{j\mid B_i\cap B_j=\varnothing\}.
$$
The right side counts unordered disjoint pairs twice. Consequently $\chi=2F+1-E$ is odd, impossible on a Klein bottle. In particular deletion of **every** single terminal must leave a nonzero inequality. This additional obstruction is not used by the computation.


## 6. A consequence for the remaining sizes

At $9\le N\le11$ under the same face cap and map rules, at least **ten distinct left membership words** are necessary. Otherwise partition the terminals into exactly nine nonempty blocks, keeping each block within one membership class. This is possible by splitting classes as needed. Orienting a left cut differently flips an entire bit and does not change the classes.

A pair in one block is never separated on the left. By the Bell equality and positive right weights, it is never separated on the right either. Every term is therefore a union of blocks on each shore. Passing to the nine blocks preserves distinct cuts, compatibility, quadrants, incidences, and the entire surface. All required graph tests on the blocks hold by using one representative per block and isolating the other terminals. These include the Bell identities, the four-leaf tests and coverage stars. The finite exclusion used only those tests, so we obtain a contradiction at $K=9$. The induced inequality need not itself be a facet.

