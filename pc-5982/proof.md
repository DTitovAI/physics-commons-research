# A one-edge replacement theorem for persistent ranks

**Scope.** The family requested in PC-5982 is a promise family. Its inputs are explicit Euclidean distance matrices, a pair of thresholds and a growing degree. The algorithm reconstructs a public arithmetic instance from the distances and uses a quantum algorithm for that instance. There is no claimed generic quantum speedup on arbitrary data, no lower bound against classical algorithms without an assumption, and no need to prepare a uniform simplex state. The topological construction and the rank identities are unconditional.

## 1. Statement

Let a binary constraint problem consist of $k\ge2$ finite variables, arbitrary finite domains and allowed pairs of values between variables. Here binary refers to the arity of a constraint. Leave unmentioned pairs unrestricted. Let $A$ be the number of solutions. Restrict each domain to a specified subset, possibly empty, leaving the pair constraints unchanged. Let $B$ be the number of surviving solutions.

**Replacement theorem.** In polynomial time one can construct $N$ points given by their integer Euclidean distances, thresholds $r_1=10N$, $r_2=10N+1$ and degree $d=k+1$ such that

* just one new edge enters the Rips graph at the second threshold,
* each endpoint is connected and has reduced rational homology only in degree $d$, of dimension $A$ there,
* the rank from the first endpoint to the second in degree $d$ is exactly $A-B$.

The two unlabeled endpoint Betti vectors alone contain no information about $B$ if $A$ is known. The rank identity also holds over every field. We first construct the graphs. Section 4 realizes them by Euclidean distances.

## 2. A basis with functorial restriction

Make a color for each variable. Its vertices are the values of that variable and one extra vertex called its anchor. There are no edges within a color. Between colors use the allowed pairs and all pairs involving an anchor. Let $C$ be the flag (clique) complex. Let $C_0$ be the induced subcomplex retaining all anchors and only the selected real values. This is the colored whiskering construction applied to the compatibility complex (see Cook–Nagel and Biermann–Van Tuyl in the references). The following basis description is useful because the inclusion matters.

Every compatible face $\sigma$ of real values, including the empty face, determines a facet by adding the anchors in all missing colors. Process these simplices in increasing order of the size of $\sigma$. Begin with the simplex of anchors. On attaching the facet for $\sigma\ne\varnothing$ its intersection with the earlier complex is the union of the codimension-one faces obtained by omitting one of its real values. Indeed a face containing all those real values could only have arisen from a real superset, and deletion of any one value permits an earlier completion. If $|\sigma|<k$ the intersection is a nonempty cone on a missing color's anchor, hence adds no reduced homology. If $|\sigma|=k$ the intersection is the full boundary. The reduced homology exact sequence now adds one class in degree $k-1$, with no other changes. For $k=2$ the complex before each full attachment is already connected.

Explicitly a solution $(v_1,\ldots,v_k)$ has cycle equal to the join of the zero-cycles $[v_i]-[\perp_i]$ in color order, where $\perp_i$ denotes the anchor. Alternating expansion makes the boundary vanish and the all-real facet has coefficient one only in this cycle. There are no $k$-simplices. These cycles are a basis and the inclusion $C_0\hookrightarrow C$ maps its basis to a subset of this basis. Thus this map is injective on the only possible nonzero reduced homology, of ranks $B$ and $A$ respectively.

## 3. Replacing classes on one edge

Use the convention that $J*L$ takes disjoint vertex sets and all cross edges in addition to the two original graphs. Its flag complex is the simplicial join. Suspension $\Sigma$ joins with two nonadjacent vertices. A join with a nonempty contractible complex is contractible, and joining with a circle shifts reduced homology by two. These follow, for example, by realizing the join topologically and applying the suspension isomorphism twice. All homology groups in this section are reduced.

**Piece I, removal.** Put $F=\Sigma C$ with suspension vertices $r,s$, and $F_0=\Sigma C_0$ with those same vertices. Join two nonadjacent vertices $a,c$ to all of $F$. Add a vertex $b$ adjacent to $c$ and to all vertices of $F_0$, and to no others in this piece. In particular $a,b$ are not yet adjacent.

Before adding $ab$ the retraction $b\mapsto c$ removes a dominated vertex, so the piece has the homotopy type of $\Sigma F$. Concretely the identity and the retraction followed by inclusion are contiguous, since each face containing $b$ can be enlarged by $c$. The common link of $a,b$ in this piece is exactly $F_0$. Adding $ab$ attaches the contractible complex $[a,b]*F_0$ along $\{a,b\}*F_0=\Sigma F_0$, where the braces here mean two isolated vertices. Under the retraction the attaching map is the suspension of the inclusion $F_0\hookrightarrow F$. In degree $d=k+1$ it is injective with image the $B$ selected basis vectors by Section 2. The Mayer–Vietoris sequence gives the quotient of dimension $A-B$ in degree $d$, with no kernel contribution in degree $d+1$ and no other reduced homology. The inclusion of the old piece into the new one is surjective in degree $d$.

**Piece II, creation.** Take a fresh copy $D$ of $C_0$. Join it to the path $a-u-v-b$ with three edges. This piece is contractible. After adding $ab$ the path becomes a four-cycle without diagonals. Its join with $D$ has exactly $B$ classes in degree $d$ and no other reduced homology.

**Gluing.** Identify one anchor of $D$ with its corresponding anchor $z$ of $C_0$ in Piece I. Identify the two copies of $a$ and likewise $b$, with no other identifications and no edges between private vertices of different pieces. Take the union of graphs. No clique can contain private vertices of both pieces. The two flag complexes intersect in the path $a-z-b$ before the change, and in the filled triangle $azb$ after it. Both intersections are contractible. Thus the endpoint reduced homologies are the direct sums of those of the two pieces via the canonical inclusion maps, compatibly with the edge insertion. The sole new graph edge acts in both pieces at once. The first loses $B$ classes, the second contributes $B$ new ones. The image rank is $A-B$, as asserted. A single Rips edge can add many simplices. Treating it as a single column of one boundary matrix would miss this effect.

## 4. The distances and optional labels

Attaching disjoint pendant paths to specified core vertices at both endpoints changes neither endpoint homology nor the map: collapse the paths in the same way at both thresholds. This will make public input wires recognizable after any permutation.

For the resulting $N$ vertices assign off-diagonal distance $L=10N$ to old edges, $L+1$ to $ab$, and $L+2$ to all other pairs. The diagonal is zero. Write the entrywise squared matrix as $L^2(\mathbf1\mathbf1^\top-I)+E$. Its perturbation has operator norm at most $(N-1)(4L+4)<L^2$ by the row-sum bound. With $P=I-\mathbf1\mathbf1^\top/N$, the centered Gram matrix $-P D^{\circ2} P/2$ is therefore positive definite on $\mathbf1^\perp$ and zero on constants. A Gram factorization yields Euclidean points: evaluating the quadratic form on $e_i-e_j$ recovers the squared distance. Coordinates are not part of the input. The dimension can be $N-1$, all distances use $O(\log N)$ bits, and the thresholds include equality. This proves the geometric statement.

## 5. Two explicit arithmetic families

Let $h$ be an $m$-bit product of two distinct primes. The hardness assumption below refers only to such inputs. Use $m$-bit unsigned variables $x,y$ and require

$$
1<x<y,\qquad xy=h
$$

using a full $2m$-bit product. There is exactly one such pair, $x=p$ the smaller prime and $y$ the larger. Given $h$ alone build a Boolean circuit by schoolbook multiplication with ripple carries and bit comparisons. No factorization is used to construct the circuit.

Use one two-valued variable per wire. For a two-input Boolean gate add a variable of four values encoding its input tuple and require consistency with the input wires and the output truth table by three binary relations. Repeated input wires simply impose both constraints. Fix a wire by joining it in the constraint problem to a new singleton variable with the desired allowed value. In particular fix the low $m$ product wires to the bits of $h$, all higher product bits to zero, and the two inequality checks to true. Constants are fixed likewise. Every valid input extends uniquely to all auxiliary variables, since all gates are deterministic. This is a parsimonious translation and the number of colors is $O(m^2)$.

* **Factor as rank.** Add a free $m$-bit word $t$ and compute the Boolean output $w=[t<x]$ without fixing it. There are $A=2^m$ solutions. For the domain restriction retain only $w=0$, so $B=2^m-p$. Section 3 gives

$$
(b_d^{1,1}, b_d^{1,2}, b_d^{2,2})=(2^m,p,2^m).
$$

* **One-class version.** Omit $t$. For a public bit index $j$ fix a one-hot vector of $m$ wires selecting $j$ and let $w$ be the selected bit of $x$, counted from the least significant bit at zero. Again retain only $w=0$. Now $A=1$ and the three ranks are $(1,\operatorname{bit}_j(p),1)$. Even when both endpoints have a unique positive-degree class it can be hard to decide whether that class persisted.

**Decoding an unordered matrix.** For each public bit in order, mark two core vertices of the first copy of $C$: the real value 1 of the corresponding wire and the real singleton at its fixing constraint. Attach one path to each marked vertex, with distinct consecutive positive lengths starting at one in the declared order. The first $m$ pairs refer to product bits, least significant first. In the one-class family the next $m$ pairs refer to the selector. The two marked vertices of a pair are adjacent at the first threshold exactly when the bit is one. The paths therefore identify locations, without giving the unknown factor. Core vertices have degree at least two: every color sees anchors of other colors and the other join or suspension vertices supply neighbors. Marked core vertices have degree at least three after the paths are added. Peel each leaf path up to its first branching vertex, sort by length and read the indicated edges. This recovers $h$ and, in the second family, $j$, from the matrix alone. The choice of family is fixed in advance for each of the two algorithms. Path lengths sum to $O(m^2)$. The shown multiplier has $\Theta(m^2)$ gates, so $N=\Theta(m^2)$ and $d=\Theta(N)$ for this implementation. No label oracle, additional coordinates or hidden circuit description is supplied.
## 6. Matched-input complexity

**Assumption (classical).** There is no uniform randomized worst-case polynomial-time algorithm which, for every binary product of two distinct primes, outputs a nontrivial factor with probability at least $2/3$. This is an assumption on a promise search problem. No claim of classical hardness for particular small numbers is intended.

**Quantum upper bound.** Use either promise family separately, including all simultaneous permutations of the matrix rows and columns. The query may be any subset of $(1,1),(1,2),(2,2)$ and the hard task includes $(1,2)$. One scan of the $N^2$ entries suffices to build the adjacency table and the degree and leaf lists. Walking the disjoint paths and sorting their lengths recovers the public data. Even rescanning whole rows at each visited vertex costs $O(N^2)$ word operations in total. All these data have $O(\log N)$ bits per entry. This preprocessing can also be carried out with polynomial overhead on sequential tapes. There is no unit-cost quantum query to the input.

Use the bounded-error quantum factoring algorithm of Shor on the recovered $m$ bits, prepare ordinary computational-basis registers and fresh work qubits, and sort the two factors. A returned divisor can be checked by division and a fixed polynomial budget of amplification suffices for success at least $2/3$. Apply Section 5 to output the requested integers as ordinary binary strings. This also gives the joint success guarantee for all queries, using only one successful factorization. For the diagonal entries alone the algorithm does not need factoring. Output lengths are at most $m+1$ bits per rank. The upper bound in a standard uniform bit/gate model is polynomial in $N$ including classical access, preprocessing, initialization, measurements and output. There is no Laplacian-gap, simplex-density or sampling assumption. The promise is the explicit structured family itself, and recognizing membership outside the promise is unnecessary.

**Classical comparison.** Allow all uniform randomized classical algorithms on precisely the same input, with the same success requirement of $2/3$ on each promised instance. A solver returning ranks to absolute error strictly below $1/2$ on success can simply round. Given $h$, generate the full matrix, using any fixed ordering, and ask for the off-diagonal rank. In the factor family the answer immediately gives $p$. In the one-class family use $m$ instances, one for each bit. Amplify each by taking a majority of $O(\log(m+1))$ independent calls so its error is at most $1/(3m)$. The union bound suffices. Matrix construction, repetition and reading the answers are polynomial in $m$. Thus either polynomial-time classical solver contradicts the assumption.

In particular if $Q(N)$ is a polynomial upper bound on the quantum cost above, a worst-case classical bound $O(Q(N)^2\,\mathrm{polylog}(N))$ would give the forbidden algorithm. The same argument excludes any fixed polynomial overhead. This is a conditional asymptotic separation in worst-case complexity, without an explicit exponential lower bound, a claim at every size, or a practical crossover estimate. With fixed degree one can enumerate all relevant simplices in polynomial time and this argument would not apply.

**A separate counting consequence.** Given any Boolean circuit with $s$ free bits, use just its deterministic gate constraints, fixed constants and a distinct output wire. Do not require an accepting output in the original system. Pin the output to zero only for the restricted system. Each input has a unique extension, so $A=2^s$, $B$ counts rejections and the image rank counts accepting inputs exactly. Dummy variables with singleton domains can ensure $k\ge2$. This gives a parsimonious reduction from circuit counting with known endpoint ranks and one edge insertion. There is no assertion of efficient quantum counting for that family.

## 7. Relation to other results

Colored whiskering, Euclidean embedding by a perturbation of a regular simplex, and quantum factoring are ingredients, not novelty claims. The contribution here is the explicit removal and simultaneous creation construction on **one common edge**, with a compatible basis for the selected subspace, and two applications to exact unnormalized ranks on ordinary distance matrices. The promise deliberately encodes arithmetic. It gives no reason to expect a factoring algorithm to speed up the analysis of arbitrary experimental clouds.

Relevant prior work gives strong related results. Gyurik and collaborators investigate persistence using harmonic information. McArdle and collaborators analyze access and precision costs. The works of Lowe and collaborators and of Xin concern normalized persistence. In particular Xin's Theorem 1.1 gives a hard pair of normalized values $3/4,1/8$ with initial Betti number eight, hence ranks six and one, with endpoint spectral promises. Thus small integer rank gaps are already present in the literature. A hardness reduction alone does not supply our algorithm on a family allowing arbitrary permutations, and we do not infer any spectral guarantee for our construction. The question addressed here is the stated PC-5982 family question, not every variant in the compendium. Earlier Physics Commons submissions [317](https://github.com/OpenRSI-Foundation/physics-commons/issues/317) and [321](https://github.com/OpenRSI-Foundation/physics-commons/issues/321) use related arithmetic hardness reasoning in different models.

### References and comparison sources

* [Physics Commons PC-5982](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5982) and [the compendium, Section 9.2](https://arxiv.org/abs/2610.32595).
* [Cook and Nagel](https://arxiv.org/abs/1003.4447) and [Biermann and Van Tuyl](https://arxiv.org/abs/1202.0044) on whiskering and balanced complexes.
* [Shor, Polynomial-Time Algorithms for Prime Factorization and Discrete Logarithms on a Quantum Computer](https://arxiv.org/abs/quant-ph/9508027).
* [Clique homology hardness](https://arxiv.org/abs/2209.11793), [quantum persistence](https://arxiv.org/abs/2410.21258), [streamlined quantum TDA](https://arxiv.org/abs/2209.12887), [normalized persistence problems](https://arxiv.org/abs/2607.03278) and [Xin, Theorem 1.1](https://arxiv.org/abs/2610.00075).
