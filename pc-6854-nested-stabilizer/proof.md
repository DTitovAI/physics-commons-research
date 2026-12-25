# A nested stabilizer tiling with a noise threshold, bounded disjointness and a restricted gate set

## 1. Statement and scope

Under the tile-and-open-leg definition of [PC-6854](https://openrsi.foundation/openrsi-physics/commons/p/PC-006854/) there is a single assignment of stabilizer tensors on the regular hyperbolic $\{5,4\}$ tiling, with one protected central qubit, such that the codes obtained by successive complete coronae have

* a decoding threshold at least $2^{-32}$ for local stochastic boundary noise,
* $D\le16$ at all sufficiently large radii,
* no universal set of fixed logical gates admitting **unitary** local-noise-preserving (LNP) implementations in the sense of Webster et al. [1].

The first two assertions refute necessity of unbounded disjointness. The third shows that bounded disjointness with a threshold does not imply universality. We do not determine whether a *different* such family can realize a universal LNP set. We give the additional scope of the gate obstruction for channels in Section 6.

We allow site-dependent stabilizer tensors, including product factors and same-layer bonds. All outer legs are actual physical qubits. Only a sparse subset carries the encoding. This is an existence construction with a deterministic, finite but very expensive prescription for each successive layer. It requires neither a positive rate nor a perfect-tensor rule, bulk reconstruction axiom, fast encoder or noisy-circuit threshold. None of these is imposed in the stated question.

## 2. Growing a good block one elementary gate at a time

We first build one infinite Clifford encoding circuit on a growing list of wires. From length $n_0=256$ onward, at every elementary gate cut with $m$ wires, the code encodes one qubit with distance strictly greater than $m/16$. An appended wire is initialized to zero. Even the cut just after appending must meet the bound.

Work modulo scalar Pauli phases. At length $n$ sample the image of the trivial one-qubit code (one free wire and $n-1$ zeros) under a uniform Clifford modulo global phase. For any given nonidentity Pauli the probability to be in the normalizer outside the stabilizer equals
$$
 \frac{3\,2^{n-1}}{4^n-1}\le 2^{1-n}.
$$
Indeed Clifford conjugation permutes the nonidentity Paulis transitively. The trivial code has three choices of nonidentity action on the free wire and two choices $I,Z$ on each zero wire. Transitivity follows by local basis changes to $Z$ and reduction of a nonempty $Z$-string to one site by CNOTs and a swap.

At stage $n$ append a zero and apply an independent uniform Clifford $G$ on $m=n+1$ wires. Fix in advance a deterministic compiler with at most $100m^2$ gates $H,S,\mathrm{CNOT}$ per Clifford. For clarity, reduce the conjugated $Z_1$ to $Z_1$ by the preceding elimination. Its anticommuting partner has first letter $X$ or $Y$, made $X$ by a phase gate if needed. Clear each remaining Pauli letter of this partner with a controlled Pauli from wire 1, preserving $Z_1$. Controlled Paulis use one CNOT conjugated on the target by local basis changes. Correct signs by single-wire Paulis. The remaining Clifford fixes the first matrix factor pointwise, so recurse on the other wires and reverse the reduction to compile. A swap takes three CNOTs, $S^{-1}=S^3$, $Z=S^2$, $X=HZH$, and even counting inverses there are fewer than $100m$ gates per elimination on $m$ wires. Use increasing wire order and a fixed order of basis changes. Compilation depends on $G$ alone.

Fix $G$, one prefix including the empty prefix, and a Pauli of weight at most $m/16$ at its output. Pull it back through the prefix. Its last letter must be $I$ or $Z$ and its restriction to the first $n$ wires must be a nontrivial logical Pauli of the starting code for it to be a nontrivial logical after the prefix. The latter event has probability at most $2^{1-n}$ over the starting code for this fixed pullback, also when the restriction is identity. Low-weight stabilizers cause no problem.

The number of Pauli strings to test is at most
$$
 \sum_{w\le m/16}\binom mw3^w \le 64^{m/16}(1+3/64)^m < 2^{m/2}
$$
by weighting the binomial expansion by $64^{-w}$ and using $(67/64)^8<2$. Thus the probability that some prefix is bad is at most
$$
 \epsilon_n=(100(n+1)^2+1)2^{1-n+(n+1)/2}.
$$
This is less than $1/16$ at 256 and decreases thereafter, by the ratio bound $((n+2)/(n+1))^2/\sqrt2<1$.

**Deterministic infinite prescription.** Call an encoded start safe if at most a quarter of all $G$'s have any bad prefix. At least $1-4\epsilon_n$ of uniform starts are safe by Markov's inequality. Safety includes good distance at the current length since any too-small representative survives the append. Choose the first safe starting encoding at 256. From a fixed safe start, at least three quarters of all continuations have good distance at every prefix. Independently of which start was fixed, the *unconditioned* endpoint under uniform $G$ is a uniform encoded start at $n+1$, by multiplication by the fixed extended encoding Clifford. Fewer than a quarter of endpoints are unsafe. Hence choose the first continuation satisfying both tests. No independence between those two tests is needed. Iterate.

For a literal ordering, enumerate Clifford actions by their signed images of $Z_1,X_1,\ldots,Z_m,X_m$, lexicographically with positive sign first and $I<X<Y<Z$. They can be generated by closure under the elementary gates, whose sufficiency was just shown. Use the first shortest single-wire basis change in generator order $H,S$, first available pivot, and increasing remaining indices. Distance and the safe-start test require only finite enumeration of Pauli strings and Clifford actions. In particular the safe-start test inspects **one stage** without calling the test on any future endpoint.

## 3. Two distances, one protected qubit

Encode the central qubit by the isometry $|b\rangle\mapsto |b\rangle|b\rangle$ on computational basis states $b=0,1$. This is a CNOT into a zero, used coherently. Encode each output separately with the preceding prescription. Finite initialization to the two starting codes may use any of their prescribed compilations. At milestone $t\ge0$ let the two sizes be
$$
 n=256+t,\qquad m=256+\lfloor\sqrt t\rfloor .
$$
Advance the first by one stage and then, if needed, the second by one. Serialize the gates. At all intermediate cuts after initialization, both distances exceed one sixteenth of the respective current lengths, $m\le n$, both lengths diverge and $m/n\to0$. Here and below $n,m$ denote the actual sizes at a cut. Every stage takes finitely many cuts.

## 4. A single tiling for every cut

Use congruent regular right-angled hyperbolic pentagons. Start with a single tile. Take as one layer all new tiles incident to the old disk at an edge or a vertex. One can see the required incidence structure directly.

The old boundary angles are either $\pi/2$ or $\pi$. Glue a tile along each boundary edge. At a straight vertex join the two new adjacent tiles along their adjacent sides. At a right-angle vertex insert one more tile between them sharing the two adjacent sides, so that the old vertex is surrounded by four tiles. The new layer is a cycle. Each edge tile has one inward edge, two cycle edges and two outward edges. Each inserted tile has zero inward edges, two cycle edges and three outward edges. Outer endpoints of cycle edges have angle $\pi$, and the remaining new corners have angle $\pi/2$.

For completeness the abstract gluing embeds. It is a disk, formed by adding a subdivided annulus, with angle $2\pi$ at every interior vertex. Develop its pentagons in the hyperbolic plane by reflection across sides. Development is consistent since the disk is simply connected and the four sectors at each interior vertex give trivial return. At every point it is locally isometric onto a locally convex region, including the two boundary angle types. A shortest path in this compact intrinsic disk maps to a local geodesic and hence to a geodesic segment. Distinct points therefore have distinct images. The construction continues in the regular tiling. Each step contains all edge neighbors as well, so every tile is eventually included by connectedness of the dual graph.

Route each old boundary wire through its own edge tile to one of its two outward legs, chosen first in clockwise order. Prepare every spare leg in $|0\rangle$, marking one as a new active wire on an append step. At the center use the copying isometry with two outward wires, fixing the other three to zero. Fix an initial side and orientation to order all choices. A single-wire Clifford just replaces the straight wire tensor. For one CNOT in a layer use the clockwise path along the cycle from the control tile to the target tile. At the control, copy the computational basis bit onto that outgoing bond while also passing it out radially. At each intermediate tile pass the bit unchanged along the cycle independently of all radial wires. At the target, for incoming bond bit $b$ apply $X^b$ to the target wire and end the path. Fix unused cycle bonds to zero at both ends. With no active CNOT the entire cycle is fixed. The contraction yields exactly the required controlled operation, by summation over the consistent bit along this path.

These tensors are stabilizer tensors. Straight wires are Bell tensors, copy and parity constraints are uniform superpositions on binary linear subspaces when read as tensors, and the other operations use stabilizer states and Clifford gates. Use unnormalized equality tensors or absorb overall scalar factors into normalization of the boundary isometry. A long bond path is a contraction, with no requirement of a constant physical execution time. The only open interior leg is the original input. In particular every complete corona cut, including cuts inside a compiled Clifford, is one of the prescribed codes tensored with zeros. No previously assigned tensor is changed. The radius indexes whole coronae, not an arbitrary subset of tiles in a corona.

## 5. Uniform disjointness bound and noise threshold

For either block of active length $l$, minimum-distance recovery corrects all errors supported on at most $\lfloor l/32\rfloor$ active wires. Indeed the product of any two Pauli errors of these weights has weight below the distance, hence compresses to zero or a scalar. The error-correction criterion extends by linearity to operators on those supports. Recover both blocks and invert the repetition encoding, ignoring the idle qubits. This corrects even joint errors meeting both weight bounds, by expansion in products of Pauli bases and arbitrary operators on the idle system. The idle subsystem starts in a fixed product state.

For a local stochastic error of rate $p$, the probability of exceeding the bound in one block is at most
$$
 \binom l{\lfloor l/32\rfloor+1}p^{\lfloor l/32\rfloor+1}
 \le (2p^{1/32})^l .
$$
Apply a union bound to the two blocks. Both powers vanish for $0<p<2^{-32}$, uniformly over correlations and independently of the number of idle qubits.

Every Pauli representative of logical $X$ must have weight greater than $n/16$ **inside the large block**. It maps the encoded zero to the encoded one, and the matrix element of an operator of weight below the large-block distance between those two large-block words vanishes. The same support necessity holds for any operator with a nonzero off-diagonal logical matrix element, by expansion on the occupied sites. Therefore a collection of representatives of $X$ with at most $c$ uses of each physical qubit satisfies
$$
 N_c(X)\,n/16 \le cn .
$$
This single choice of logical Pauli for every $c$ bounds the minimum in the problem and hence $D\le16$. The finitely many initialization layers have finite disjointness as well. In fact the central copying constraint already forces every logical flip to touch each branch before the two blocks reach size 256. The boundedness is compatible with growing distance because both branch lengths go to infinity.

## 6. Why this example is not universal

A representative $Z_s$ of the central logical $Z$ lives entirely on the small block, with weight at most $m$. Each fixed logical unitary $U$ implemented by physical unitaries of bounded spread has a representative of $UZU^\dagger$ supported on at most $C_U m$ sites, by conjugating $Z_s$. For large layers this is less than $n/16$. Section 5 makes $UZU^\dagger$ diagonal in the computational basis. It has eigenvalues $+1,-1$, so it is $\pm Z$. This condition defines a closed proper subgroup of the logical unitary group. Products of fixed generators in it cannot approximate a Hadamard. With any fixed number of copies the same reasoning for each $Z_s$ preserves the diagonal algebra, again excluding universality.

This covers unitary LNP implementations in [1, Section II, Theorem 1 and Corollary 1]. Directly, insert the physical $Z_s$ fault with probability $p^{|\operatorname{supp} Z_s|}$ at the input and otherwise do nothing. This is local stochastic input noise of rate $p$. If its propagated fault has support $w$ and the output rate is bounded by some fixed $q<1$, then $p^{|\operatorname{supp} Z_s|}\le q^w$, giving $w=O(m)$. For a physical unitary this remains true even if the output mixture is re-expressed with other unitaries: its Choi matrix has range spanned by the vectorizations of the identity and the propagated Pauli. Each unitary in any such ensemble belongs to that span. Any nonzero coefficient of the propagated Pauli forces support on all its support sites, and those terms have total probability at least the input fault probability by projection onto the normalized vectorized traceless Pauli conjugate. Here $0<p,q<1$.

The same algebraic obstruction applies to any implementation that carries a representative of $Z$ to a representative with bounded support expansion. There is also a direct extension when a channel acts exactly as the logical gate on the code and its effective output noise on the code has a stochastic support representation whose rate $q(p)$ tends to zero with $p$. Fix $p>0$ with $2q(p)^{1/16}<1$. On the ideal preimage of logical zero, the rare input fault above gives probability $p^{|\operatorname{supp} Z_s|}|\langle1|UZU^\dagger|0\rangle|^2$ of the encoded one at output. In the effective stochastic representation this probability is at most $(2q(p)^{1/16})^n$ by Section 5 and the large-block support test. Since $m=o(n)$, the matrix element must vanish. This extension explicitly requires the stated rate control. The proof makes no claim about unrestricted recovery-assisted protocols or approximately noise-preserving channels.

## 7. Relation to existing results

* [1] P. Webster, M. Vasmer, T. Scruby and S. Bartlett, [Universal fault-tolerant quantum computing with stabilizer codes](https://doi.org/10.1103/PhysRevResearch.4.013092), Sec. II.B. The tensor-network question motivates this construction. We use the unitary LNP convention of Corollary 1. Our obstruction uses unequal support scales and does not deduce boundedness of disjointness from the gate result.
* For the support-counting framework see [Jochym-O'Connor, Kubica and Yoder](https://arxiv.org/abs/1710.07256). We use the order of extrema on the PC card and bound a single Pauli for every multiplicity.
* [Cree et al.](https://arxiv.org/abs/2103.13404) study geometric reconstruction assumptions. The present construction only uses the tiling definition. [Steinberg et al.](https://arxiv.org/abs/2504.10386) discuss heterogeneous codes with error correction. [Dua et al.](https://arxiv.org/abs/2610.06730) give finite codes with gate-dependent partitions. Neither finite universality examples nor syndrome-corrected protocols by themselves provide an asymptotic LNP universal family here.

The proposed steps are the deterministic all-prefix growth prescription, its nested tiling implementation, and the two support scales giving a counterexample to both the necessity of diverging disjointness and the sufficiency of bounded disjointness for universal unitary LNP gates.

In particular [PC-6853, submission 7017](https://github.com/OpenRSI-Foundation/physics-commons/issues/7017) assumes bounded-diameter checks in a fixed-dimensional Euclidean lattice. No such check geometry is imposed here. The broader existence issue also appears in [PC-6852, submission 4160](https://github.com/OpenRSI-Foundation/physics-commons/issues/4160).
