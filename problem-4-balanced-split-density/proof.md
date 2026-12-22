# A sharp qubit-density bound for balanced cubic edge encodings

## The result and its scope

On the simple cubic lattice consider [Problem 4](https://openrsi.foundation/openrsi-physics/#task-fermion-encoding-lattice-v2) at maximum physical weight four. Take a periodic cell with $M$ sites and $Q$ qubits. Assume the following structural conditions, after independent single-qubit basis changes if necessary.

1. Each vertex parity is $Z$ up to sign on its own data qubit, with distinct data qubits for distinct vertices.
2. Each edge acts on the data qubits of its endpoints only among the data qubits. It may additionally act on any auxiliary qubits.
3. At each vertex, three incident edges use $X$ and three use $Y$ on its data qubit.

Split each vertex into its $X$ and $Y$ vertices, attaching each edge to the two corresponding parts. Denote the resulting graph by $H$. Let $F$ count split vertices per cell on **no** 4-cycle of $H$, and let $S_4$ count 4-cycles per cell, each cycle counted once. The counts are for the infinite periodic graph, so no short cycle from a small periodic identification is included.

**Theorem.** Every encoding in this class satisfies
$$
 \frac QM\ \ge\ \max\left\{2+\frac{F}{2M},\ \frac52-\frac{S_4}{M}\right\}.
$$
Thus $Q/M\ge2$. Equality requires that every split vertex lie on a square. If $H$ has no square, $Q/M\ge3$. Both endpoint bounds are attained in the benchmark by explicit checked encodings below. The lower bound needs only the generator commutations and edge weight. No shape, proximity, symmetry or independence constraint is imposed on the auxiliary supports beyond periodicity for counting. The argument permits repetitions of the same two-qubit support and cancellations of local anticommutations. It does not cover other vertex parities, extra data factors on edges, or unbalanced splits.

## 1. Counting anticommuting pairs

Delete the two endpoint factors of each edge and call what remains its auxiliary word. This word has weight at most two. Two auxiliary words anticommute exactly when their edges in $H$ share a vertex. Indeed on the original lattice the required anticommutation at a common site is already supplied by the data qubit if the letters differ. A pair with equal letters must get its anticommutation from the auxiliary words. All other pairs commute.

The graph $H$ is simple, cubic and bipartite. Two distinct vertices have at most two common neighbors. This follows by projection onto the original lattice, which has this property, and the two copies of one site have no common neighbor. In particular there is no $K_{2,3}$. The four neighbors of an edge in the line graph form two disjoint adjacent pairs. Adjacent edges have just one common neighbor there, and disjoint edges have at most two.

Each anticommuting pair has exactly one position with two different nonidentity letters, by the weight bound. Charge that pair to this position $q$. The common split vertex is its center. There are $6M$ charges per cell. A charged pair of edges is a square corner if the edges occur together on a square of $H$. Count the following at a position $q$:

* $a$ is its number of charges,
* $f$ counts charges whose center is on no square,
* $b$ counts charges that are square corners.

We prove the two inequalities
$$
 a+f\le 6,\qquad a-b\le 4. \tag{1}
$$
Given these, sum over the $Q-M$ auxiliary positions in a cell. Periodic translation assigns each charge exactly once, including those involving edges across cell boundaries. The total of $f$ is $3F$, and the total of $b$ is at most $4S_4$. Hence $6M+3F\le6(Q-M)$ and $6M-4S_4\le4(Q-M)$.

## 2. Positions without a cancellation

At $q$ join the two edges of each charged pair. If no commuting pair has different nonidentity letters at $q$, this graph on words using $q$ is complete multipartite by letter. With three letters present a triple is a star in $H$ and exhausts the three edges at that vertex. A fourth edge would have to be adjacent to two of the three, which is impossible. With two letters, a singleton part gives at most four charges. If both parts have at least two edges, two edges in either part cannot be adjacent because they would need at least two common neighbors. Disjoint edges have at most two common neighbors. The only such pattern is $K_{2,2}$, forming a square in $H$. Zero or one letter gives zero charges.

At most three charges always satisfy (1). For four charges, a square satisfies it directly. The remaining pattern is a star with four leaves in the charge graph, handled next. The argument also works if there are other words at the position with no charges.

**Four-charge star lemma.** Suppose all four charges at $q$ involve an edge $e$. Its four neighbors in the line graph are the leaves. Take the two leaves $c,d$ at one endpoint of $e$. They anticommute, but their pair is charged elsewhere. They have the same letter at $q$, and they share a second position $t$ with different letters $C,D$. Their two other neighbors each, at their far ends, give sets $U,W$ of two edges each. These sets are disjoint. Every word in $U$ anticommutes with $c$ and commutes with $d$. The anticommutation with $c$ must occur at $t$, as all charges at $q$ involve $e$. At $q$ it has no mismatch with $c$ or $d$. Consequently its letter at $t$ must be $D$. Every word of $W$ likewise carries $C$ there.

The two words in $U$ anticommute with one another, hence have a common other position with two distinct letters. The same holds for $W$. If all four cross pairs commuted, the two other positions would have to coincide to cancel every mismatch at $t$. The two two-element sets of letters used there would be disjoint in a three-letter alphabet. Thus some cross pair meets in $H$. Bipartiteness and simplicity force that meeting to complete a square through $c,d$. Applying this to the other endpoint of $e$ as well shows that $f=0$.

## 3. Positions with a cancellation

Suppose two commuting words have different letters at $q$. Their supports coincide on exactly two positions $q,r$ and their letters differ at both. Call the two disjoint edges $e_1,e_2$. Independently relabel the letters at the two positions so their words are $(1,1)$ and $(2,2)$, with 0 denoting identity.

**Closed neighborhood.** Any other word meeting $q$ or $r$ must be adjacent in the line graph to at least one of $e_1,e_2$. In fact to commute with both and meet either position requires the pattern $(1,1),(2,2)$ or $(3,3)$. Duplicating a word on a different edge is impossible. The two disjoint edges would have the same four neighbors. A third word $(3,3)$ would give three disjoint edges whose product is scalar up to phase. Every other edge would have to meet an even number of the three. Thus the six endpoints have no edge leaving them. A simple cubic bipartite graph on those endpoints is $K_{3,3}$, which was excluded. This argument deals with arbitrary remote repetitions of a pair of positions.

It remains to check a finite lemma. The graph consisting of all edges meeting one of the four endpoints, including $e_1,e_2$, together with all their letters at $q,r$ and the possible remaining letters, suffices. The [enumeration](capacity.py) is part of the proof. Here is the full reduction.

1. Write $e_1=01,e_2=23$, with 0 and 2 in the same part. The optional edges $03,21$ have flags $l,r'$ equal to $00,10,11$ by swapping the two edges. The numbers of free ends at 0 and 2 are $2-l,2-r'$. Their outside endpoints may coincide across the two lists in any number $k$ of places with $l+r'+k\le2$. Up to renaming, these are all identifications, since each list is distinct. The opposite part is generated independently with flags exchanged. This gives $9+4+1=14$ graphs, possibly retaining redundant symmetries.
2. Generate the remaining words in the displayed edge order. Try every letter pair on $q,r$ consistent with the two initial adjacencies. At least one letter is present. If there is a free position try omission or one other position, using every old one and one fresh one. At a fresh position fix its first letter to 1 and introduce unused letters in order. This loses nothing under independent permutations of the three letters at each position. Check anticommutation against all earlier words. An edge to an outside endpoint must carry a second position outside $q,r$. Otherwise it could not meet any further neighbor at that endpoint, as all edges beyond the list avoid $q,r$. There is at least one such neighbor by the bipartition and simplicity.
3. For each outside vertex $v$ in this graph let $N(v)$ be the set of indices of the listed edges touching it. A still unlisted edge incident to $v$ must have anticommutation signature $N(v)$, or $N(v)\cup N(u)$ if the other endpoint $u$ is also listed. A letter on one remaining position gives the indices using a different nonidentity letter there. A fresh position gives the empty signature. Form all symmetric differences of two such signatures, allowing the empty one. This overestimates the possibilities. If $N(v)$ cannot occur alone, there must be at least $3-|N(v)|$ different eligible opposite vertices $u$ by simplicity. Reject a list only on failure of this necessary condition.
4. Count charges at both positions directly using incidence in $H$ and different letters at the position. Locate every square already present by enumerating four edges with four endpoints of degree two. The checked alternatives are four charges forming a star, or six charges all centered on vertices of the displayed squares and at least two of the charges themselves at square corners. Both give (1), with the star lemma in the former case. Further squares can only help.

The [counts](capacity.txt) are 300 word lists before step 3 and 90 after it, with 96 position tests of the first type and 84 of the second. In particular the local tests alone before step 3 need not give the correct bound. No assumption that a surviving list extends to a global encoding is needed. This finishes (1).

## 4. Sharp examples

**Every split vertex on a square.** Use a binary cell in each direction. Select unit cubes whose lower corners have coordinates all even or all odd. An edge is in exactly one selected cube, determined by the parity of its lower endpoint along the direction of the edge. A site belongs to two selected cubes. Use $X$ at both endpoints of edges in even cubes and $Y$ in odd cubes. The split graph is the disjoint union of cube graphs.

For each cube take four auxiliary qubits indexed cyclically by the four vertical rungs. On rung $i$ use $Z_i$. On the oriented horizontal cycle from $i$ to $i+1$ use $-Y_iX_{i+1}$ on the lower face and $X_iY_{i+1}$ on the upper face, reversing the sign on reversed orientations. At a rung the two rail pairs have exactly the required commutations. This uses eight data and eight auxiliary qubits per cell. [cube.py](cube.py) computes signed stabilizers as the specified ordered plaquette products, dropping identities. The [official run](check_output.txt) verifies all relations required by the benchmark for the [resulting encoding](submission/encoding.json), including the all-size rank test. It gives $Q/M=2$.

**No split squares.** Split by outgoing and incoming edges at every site. A square in the split graph would give two different ways to write a fixed nonzero displacement as $e_i-e_j$ for coordinate axes $i\ne j$. Such differences are unique. Give each split vertex an auxiliary qubit with letters $X,Y,Z$ at its three incident directions. Each edge uses the two letters of its direction on its auxiliary endpoints. [squarefree.py](squarefree.py) constructs this [example](calibration/encoding.json) with $M=1$, $Q=3$. The [separate official run](calibration/check_output.txt) verifies it.

In both cases the phase and finite-size assertions are exactly those checked by the program. It checks the infinite-lattice local tests and the two signed tori, and proves the counting condition for all prescribed sizes by a phase-free calculation. It does not verify the lower-bound argument. The density-two construction serves as an equality example, with earlier density-two results acknowledged in [the comparison](review.md).
