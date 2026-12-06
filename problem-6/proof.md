# An invariant Bloch polytope for stabilizer reductions with up to nine inputs

Denis Titov (DTitovAI), 6 December 2026. AI-assisted, computer-assisted partial result for [Problem 6](https://openrsi.foundation/openrsi-physics/#task-p1-magic-distillation-v2). The finite all-code calculation is part of the proof. The official program checks only the five-qubit control.

## Result

Let $t_*=1/\sqrt7$ and $r_*=\sqrt{3/7}$. Define $P$ as the convex hull of the six Pauli poles and the eight corners $(\pm t_*,\pm t_*,\pm t_*)$. For **every** stabilizer reduction of at most nine independent one-qubit inputs to one qubit, conditioned on any positive-probability outcome, inputs in $P$ produce an output in $P$. This includes unequal input states, signed checks, postselection, arbitrary Clifford decoding, stabilizer ancillas, adaptive operations and discarded systems.

Consequently no finite tree of such reductions with independent input subtrees can distil noisy face-axis states starting at or below $r_*$ to a pure face-axis state. Arbitrary depth, classical conditioning, and omission of intermediate twirls are allowed. The same statement holds for limits of these protocols, as $P$ is closed. The five-qubit protocol above $r_*$ makes this threshold sharp in that class. For the benchmark, any strict improvement by one code needs **at least ten inputs**, and the code cannot be assembled solely by the single-wire tree composition just described. No claim is made for irreducible larger blocks, correlated quantum inputs to a node, or multiple quantum wires between nodes.

## 1. Reduction to a finite vertex test

For a vector $w$ let $a\ge b\ge c$ be the absolute components sorted in decreasing order. The test for membership in $P$ is
$$
 \Phi(w)=a+b+(\sqrt7-2)c\le1 .
$$
The polar consists of vectors with infinity norm at most one and one-norm at most $\sqrt7$. Its maximum dot product with $w$ assigns unit weight to the largest two magnitudes and the remaining $\sqrt7-2$ to the third. In particular $\|w\|_1\le3/\sqrt7$ for $w\in P$ by convexity. This bounds the output Bloch length along every twirled face axis by $r_*$.

Fix a classical branch. A product of mixed inputs expands as a mixture of products of extreme points. For a trace-nonincreasing completely positive map the normalized output is the mixture of the normalized outputs with weights reweighted by their success probabilities. Zero-probability terms do not contribute. Pure Pauli poles may be absorbed as free stabilizer preparations. It suffices to check all independent assignments of corner states to any $n\le9$ inputs.

Feed halves of $n$ Bell pairs into the branch. Postselecting Pauli outcomes on a pure stabilizer state preserves the stabilizer property whenever the result is nonzero. Resolve discarded registers by computational basis measurements and refine any classical randomization. Each remaining nonzero Choi vector on the untouched halves and the output is a pure stabilizer state up to scale. Summing over the refinement is a convex mixture after normalization. The Choi contraction uses transposed input densities, a permutation of the eight corners.

Clifford gates on individual inputs or on the output permute the corners and preserve $P$. A pure stabilizer state is locally Clifford equivalent to a graph state. Here is a direct argument. Choose single-site Hadamard swaps maximizing the rank of the binary $X$ block in a generator matrix. With deficient rank one could row-reduce to a nonzero pure $Z$ row. Its support gives a dependence among the corresponding $X$ columns by commutation. Swapping any of those columns for the corresponding $Z$ column increases rank since the latter is nonzero at that row. Thus one can set the $X$ block to identity. Commutation makes the $Z$ block symmetric. Phase gates remove its diagonal and local $Z$ gates correct generator signs. Components of the graph disconnected from the output contribute scalars and may be dropped. A lone output is a stabilizer preparation.

## 2. Generating connected graphs

For each $N=n+1$ use connected simple graphs with one vertex reserved for output. Local complementation at a vertex toggles all edges in its neighbourhood. It is implemented on the graph state by a quarter rotation about $X$ there and opposite quarter rotations about $Z$ on the neighbours, as follows by conjugating the graph generators. Only equivalence under the moves used is needed.

The executable starts from a single vertex. At each stage it attaches a new vertex with every nonempty set of old neighbours to each preceding representative. It takes the closure of each new class under local complementation modulo vertex permutations. This covers all connected graphs inductively. Delete a leaf of a spanning tree to obtain a connected predecessor. A sequence of local complementations on retained vertices acts on the induced predecessor exactly as it would without the deleted vertex. Lift the sequence and permutations to the whole graph. Connectivity is preserved, so the transformed extra vertex has a nonempty neighbourhood, which is included in the generation step.

The primary program [allroots.cpp](allroots.cpp) allows all permutations and then tests **every** output choice in a representative. The second run [enum.cpp](enum.cpp) keeps the output fixed throughout, deleting a non-output tree leaf in the argument. Vertex refinement splits by neighbour counts within current colour classes. The program branches on every possible first member of a remaining tied class, omitting only twins interchanged by a graph automorphism. Every returned key is the packed adjacency matrix of an actual relabelling. Even redundant representatives would be harmless.

## 3. Contracting a representative exactly

Let $A$ be its binary adjacency, with root 0. For $s\in\mathbb F_2^{n+1}$ put $z=As$, $e$ equal to the number of edges induced by $s$, and $y=|s\land z|$ (even). The product of graph generators indexed by $s$ has sign $(-1)^{e+y/2}$ in the Hermitian Pauli basis. This follows by moving all $Z$ letters past the $X$ letters and using $XZ=-iY$. The unsigned letters are determined by $(s_i,z_i)$.

Conjugation by an input graph generator flips the sign of that input's $Z$ component and no other input's $Z$ component. The resulting output conjugation preserves $P$. Fix all input $Z$ signs positive. The remaining $X,Y$ signs at site $j$ are $(-1)^{b_j},(-1)^{b_j+c_j}$ for binary masks $b,c$. Thus, after multiplying by the common scale $(\sqrt7)^n$, each contribution to the unnormalized component indexed by $(s_0,z_0)$ is
$$
 (-1)^{e+y/2+b\cdot s_{\rm in}+c\cdot(s_{\rm in}\land z_{\rm in})}
 (\sqrt7)^{n-w},\qquad
 w=|s_{\rm in}\lor z_{\rm in}|.
$$
The omitted factor is identical for all four components. Sum by a Walsh transform in $b$ at fixed $c$. For fixed input mask $s_{\rm in}$ the two root bits give different component slots, explaining the assignment before the transform. The identity component $D$ must be positive since all corner states have full rank. Write $X,Y,Z$ for the three remaining unnormalized components.

The complete test is
$$
 |X|+|Y|+|Z|+(\sqrt7-3)\min(|X|,|Y|,|Z|)\le D .
$$
The program also checks $\sqrt7(|X|+|Y|+|Z|)\le3D$ separately. All comparisons use integer pairs in $\mathbb Z[\sqrt7]$, comparing squares for opposite signs. There are at most $2^{10}$ summands of coefficient size at most $7^4$ per component. The signed 64-bit additions and small scalar products have ample headroom, and the square comparisons use 128 bits. Floating point is used only to display diagnostic ratios and choose illustrative arguments.

In the all-output program complementing $c$ complex-conjugates every input. Graph amplitudes are real, so this preserves both tests. The root generator also pairs $b$ with $b$ XOR the nonempty root neighbourhood, again preserving both tests. The two involutions commute and give orbits of size four. Hence one checks $4^{n-1}$ assignments per output choice. The rooted program uses all $4^n$ sign assignments after fixing $Z$.

## 4. Exhaustion, controls and conclusion

For $n=1,\ldots,9$ the unrooted connected local-complementation class counts were
$$
 1,\ 1,\ 2,\ 4,\ 11,\ 26,\ 101,\ 440,\ 3132 .
$$
The [primary run](allroots.txt) gives 2,120,982,414 contractions, including 2,052,587,520 for $n=9$. **Zero** violated the facet test or the twirled bound. The [fixed-root run](search.txt) through eight inputs gives 120,732,308 contractions with the same conclusions. These are numbers of tested cases after the stated reductions, with possible equivalences. Independent Burnside counts recover every underlying connected graph count in both runs. A dense graph-vector calculation checks the reported maximizing arguments without the stabilizer sum. See [crosscheck.py](crosscheck.py) and [independent.json](independent.json).

The facet calculation proves closure under one node. For a tree, condition on a full classical transcript. The incoming quantum wires at each node are independent on this refinement by the disjoint-subtree hypothesis. Induction gives membership in $P$ for every surviving transcript, hence also after mixing. A noisy face state at $r\le r_*$ belongs to $P$ and the pure target lies outside. In particular a claimed single-round threshold strictly below $r_*$ must improve at $r_*$ itself, which the exact test precludes through nine inputs.

For sharpness, the conventional five-qubit checks in [protocol.json](submission/protocol.json) give, with an appropriate Clifford orientation, $t'=(10t^3-6t^5)/(1+15t^4)$ where $t=r/\sqrt3$. Thus $t'-t=t(1-3t^2)(7t^2-1)/(1+15t^4)>0$ between $1/\sqrt7$ and $1/\sqrt3$. The [official check](check_output.txt) verifies the rational control threshold $0.6547$. The new mathematical claim concerns the invariant polytope and the consequent restriction on protocols. No numerical improvement is claimed.

## 5. Rigidity of the boundary cases

There is a useful refinement for **connected pure Choi graphs with every input a corner**. For $2\le n\le9$, a boundary output is possible only at $n=5$ or $9$, and it must itself be a corner. In the five-input case the graph is locally Clifford equivalent, up to permutation, to the wheel with a pentagonal rim. In the nine-input case the Choi tensor splits into **two such six-leg tensors connected on a single qubit**. This is a statement about the tensor up to scalar and local Cliffords, independent of how a physical circuit was built. No rigidity is asserted for stabilizer-pole inputs or disconnected factors.

Here are the details of the count. The primary run gives exactly six facet equalities for $n=5$ and ten for $n=9$, zero at the other indicated sizes. Its reported maximizing labelled graphs have packed keys $10879$ and $9642516409849$, respectively. Keys are obtained by starting at zero and, for each vertex $i=1,\dots,n$, shifting left by $i$ bits and appending the low $i$ adjacency bits of that vertex. Each displayed graph is a relabelling of a representative actually tested. [equality.py](equality.py) fixes positive input $Z$ signs and counts exact corner outputs for every root of each of those two graphs, with both $b,c$ unrestricted. It checks $\sqrt7 X_j=\pm D$ separately for all three coordinates. There are exactly four assignments per root in both graphs, an entire four-element symmetry orbit. Thus these two representatives account for **all** the equality counts after the two reductions. Since each counted corner lies on a facet, no other boundary cases remain. The counts are unaffected by permutation of input coordinates. The integer calculation uses 64-bit arrays with the bounds of Section 3.

For the ten-vertex graph the cut with one side $\{0,3,4,7,9\}$ has cross-adjacency of binary rank one. Write the cross matrix as $v w^\top$. On each side keep the induced graph and add an auxiliary vertex linked to the support of $v$ or $w$, respectively. Both resulting graphs are isomorphic to the six-vertex wheel. [The output](equality.json) gives the two explicit permutations to the five-input representative and verifies full binary cut rank three for every three-versus-three split of each wheel. To reconnect, contract the two auxiliary legs with the two-qubit bra whose coefficients are $(-1)^{ab}/2$ for $a,b\in\{0,1\}$. Indeed summing over those bits gives
$$
 \frac12\sum_{a,b} (-1)^{a v^\top x + ab + b w^\top y}
 =(-1)^{(v^\top x)(w^\top y)} ,
$$
exactly the missing graph-state phase. This bra is a Bell effect with a Hadamard on one leg. Choose the original output on one side. The opposite wheel now has five inputs and sends one wire to the output-side wheel, which also has four external inputs. Both are stabilizer reductions up to normalization. This proves the claimed decomposition.
