# Pauli obstructions for low-complexity eight-ququart encodings

Choose two binary qubits per ququart. Throughout, Paulis are Hermitian and labels ignore overall signs. For a pure state write $r_P=\langle P\rangle$. A *complete commuting group* is an unsigned maximal isotropic Pauli subgroup, of size $2^n$ on $n$ qubits. Put

$$b(\psi)=\max_L\ \min_{P\in L\setminus\{I\}}|r_P|.$$

Its lower bounds are invariant under arbitrary Clifford changes of coordinates.

**Result.** An eight-ququart perfect tensor has binary stabilizer rank at least three and binary stabilizer nullity at least three. These are separate restrictions. More precisely, for any pure state of nullity at most two some four-ququart reduction is at trace distance at least $1/6$ from $I/256$. For any pure superposition of two stabilizer states the corresponding lower bound is $1/(2\sqrt{65537})$, even for orthogonal stabilizer summands. The $1/3$ in the underlying *two-qubit Pauli lemma* is sharp. Optimality of the resulting eight-party distances is open here.

## 1. The sharp two-qubit lemma

For every pure two-qubit state $b(\psi)\ge 1/3$. Label its 15 nonidentity Paulis by the edges of $K_6$. To construct the labeling, take the five pairwise anticommuting matrices $XI,YI,ZX,ZY,ZZ$ as $\gamma_i$. Put $\gamma_i$ on edge $0i$ and $i\gamma_j\gamma_k$ on edge $jk$, $j,k>0$ (the scalar $i$ denotes the imaginary unit). All labels are distinct up to sign. Different edges anticommute exactly when they share a vertex. Each perfect matching is a complete commuting triple with scalar product, and every commuting triple arises this way. This is the usual two-qubit symplectic geometry. [Planat and Saniga](https://arxiv.org/abs/quant-ph/0703154)

Write $p_e=r_e^2$. Purity and Pauli orthogonality give $\sum_e p_e=3$. For pairwise anticommuting Hermitian Paulis $A_i$, one has $\sum_i\langle A_i\rangle^2\le1$: the square of $\sum_i\langle A_i\rangle A_i$ is that sum times the identity. Thus every vertex star has sum at most 1. Summing over the six stars counts each edge twice and gives 6, so every star sum equals 1. Every triangle has sum at most 1 as well.

Any edge set meeting all perfect matchings contains an inclusion-minimal such set. Their four possible shapes and lower bounds on their masses are as follows.

- A five-edge star has mass 1.
- The nine edges between triples $A,B$ have mass $3-2\sum_{e\subset A}p_e\ge1$.
- The six internal edges of a four-set have mass $1+p_{ij}\ge1$, for $i,j$ the other two vertices. Subtract the mass outside the four-set using their two star identities.
- With distinct $a,b,c$ and the remaining triple $D$, take $ab$ and all six edges from $a,b$ to $D$. Its mass is $2-p_{ab}-p_{ac}-p_{bc}\ge1$ by the triangle inequality for anticommuting expectations.

Here completeness is finite and can be checked directly: enumerate all $2^{15}$ masks, keep those intersecting every perfect matching, then keep the ones for which deletion of each included edge destroys that property. The executable independently constructs the four labeled families and tests **set equality**, giving 6 stars, 10 bipartitions into triples, 15 four-sets and 60 examples of the last type. Equivalently, the complement of a maximal matching-deficient graph is the set of cross-edges between odd cliques outside a Tutte witness. Maximality fills in the witness clique, joins it to everything and leaves $|S|+2$ odd components. The partitions for $|S|=0,1,2$ are $5+1$ or $3+3$, $3+1+1$, and $1+1+1+1$, respectively. [Finite certificate](verify_obstruction.py)

If the edges with $|r_e|<1/3$ met every matching, they would contain one of these minimal sets of size at most nine. Its mass would be strictly below 1, a contradiction. A matching with all three expectations at least $1/3$ therefore exists. To see sharpness take the tensor square of a pure qubit of Bloch vector $(1,1,1)/\sqrt3$. Every weight-two Pauli has expectation of magnitude $1/3$, and every complete commuting group contains such an operator.

## 2. States in small stabilizer codes

For an $n$-qubit pure state, nullity $m$ is $n$ minus the number of independent Pauli symmetries fixing the state up to sign. It is the number of logical qubits in its minimal stabilizer codespace. In Clifford coordinates it has form $|0\rangle^{\otimes(n-m)}|\phi_m\rangle$. Complete the fixed $Z$ group using a complete commuting group for the logical state. Physical representatives differ only by fixed signs. For $m=0$ all resulting magnitudes are 1. For $m=1$ one Pauli has magnitude at least $1/\sqrt3$ by the Bloch-sphere identity. Part 1 gives $1/3$ for $m=2$. Thus $b(\psi)\ge1/3$ for nullity at most two. A circuit with at most two single-Pauli rotations on a stabilizer input, interleaved with Cliffords, is among these states: at each rotation the Pauli stabilizers commuting with its axis lose at most one independent generator.

## 3. Superpositions of two arbitrary binary stabilizer states

Let the unsigned stabilizer subspaces of the two summands intersect in dimension $n-m$. Choose generators in that intersection with agreeing eigenvalues except for at most one marker generator of opposite sign. Modulo the intersection, the symplectic pairing between the two $m$-dimensional complements is nondegenerate: an element pairing to zero with the entire other stabilizer belongs to that maximal isotropic subspace. Choose dual bases. The common generators and these dual bases extend to a symplectic basis, which a Clifford maps to standard $Z_i,X_i$. Pauli sign corrections set the two complementary strings to $|0^m\rangle$ and $|+^m\rangle$. Dropping common fixed factors, the resulting pairs are
$$
(|0^m\rangle,|+^m\rangle),\quad\text{or}\quad
(|0\rangle|0^m\rangle,|1\rangle|+^m\rangle).
$$
The first pair has overlap $c=2^{-m/2}$ and the second has zero overlap. The construction also covers $m=0$. Standard Clifford/symplectic correspondence is described by [Dehaene and De Moor](https://arxiv.org/abs/quant-ph/0304125).

**Nonorthogonal case.** For $m\le2$ apply Part 2. For $m\ge3$, relabel the summands so the coefficient of the first has greater or equal modulus, and write the state proportional to $|0^m\rangle+z|+^m\rangle$, $q=|z|\le1$. Each nonidentity $Z$ string has expectation
$$
\frac{1+2c\Re z}{1+q^2+2c\Re z}
 \ \ge\ \frac{1-2cq}{1+q^2-2cq}
 \ \ge\ \frac{1-2c}{2-2c}>0.
$$
The expression increases with $\Re z$ at fixed $q$, and the middle expression decreases for $0\le q\le1$. These strings give a complete group on the m active qubits. Common fixed factors can always be added; an element acting only there has magnitude 1. The bound is at least $(1-1/\sqrt2)/(2-1/\sqrt2)$ throughout $m\ge3$.

**Orthogonal case.** Write the normalized marked state with coefficients $\alpha,\beta$, $p=|\alpha|^2\ge1/2$ after relabeling, $q=|\beta|^2=1-p$, $d=p-q$. On the active qubits the full computational $Z$ group has magnitudes at least $d$: the marker alone has magnitude $d$, while each nonempty data $Z$ string with or without marker has magnitude $p$. There is a second choice. Use all data $Z$ strings and choose either $X$ or $Y$ on the marker. The data-only nonidentity strings have magnitude $p$. Every product of that marker with any data $Z$ has magnitude $2\,2^{-m/2}$ times the *same* absolute real or imaginary part of $\bar\alpha\beta$, since $\langle0^m|Z_A|+^m\rangle=2^{-m/2}$ for every $A$. The better marker therefore gives at least $\sqrt{(1-d^2)/2^{m+1}}$ on those products. It follows that
$$
b(\psi)\ \ge\ (1+2^{m+1})^{-1/2}.
$$
Indeed either $d$ already reaches this bound or the square-root term does. For $m\ge1$ the remaining $p$ is at least $1/2\ge(1+2^{m+1})^{-1/2}$. For $m=0$ there are no data-only nonidentity products, and the result also follows from the Bloch sphere. Zero branch coefficients give stabilizer states directly.

## 4. From Pauli support to four-ququart marginals

Ball, Moreno and Simoens identify the binary Pauli representation for ququarts and exclude both additive $[[8,0,5]]_4$ and $[[7,1,4]]_4$ codes. Hence every complete commuting group on 16 qubits has a nonidentity Pauli supported on at most four ququarts. Otherwise its joint eigenstate would have maximally mixed four-party marginals by Pauli expansion and would be an additive counterexample. This conclusion is applied to the physical group *after* transporting it back from the Clifford coordinates in Parts 2 and 3. [Ball, Moreno and Simoens, §§3 and 5.2](https://arxiv.org/html/2401.06618v2)

Choose the complete group certified above. For a four-site set $S$ containing the support of the resulting Pauli $P$, duality gives $D(\rho_S,I/256)=\tfrac12\|\rho_S-I/256\|_1\ge |r_P|/2$. Nullity at most two therefore implies $D\ge1/6$. In the orthogonal-pair case $m\le15$, so $D\ge1/(2\sqrt{65537})$. The nonorthogonal bounds are larger. This argument includes arbitrary local changes of basis on the ququarts by invariance of the marginal condition and trace distance.

A pure seven-ququart distance-four encoding of a four-level logical system would produce the eight-party state by maximally entangling its logical input with a reference. Erasure of three sites makes the joint reference-and-three-site marginal maximally mixed. Taking complements covers every remaining four-site cut. Thus the same resource requirements apply to this encoding state, for every logical basis. The converse equivalence is also known. The restriction concerns the encoding state; one must not infer the same bound for each separately chosen physical codeword. [Huber and Grassl, Proposition 7](https://arxiv.org/abs/1907.07733)

Yi Yu previously excluded dihedrally symmetric flat quadratic-phase ansätze for eight ququarts, and studied other symmetries on an eighth-phase grid. The present restriction uses Pauli stabilizer rank and nullity and allows arbitrary amplitudes and relative phases in each covered class. We found no prior proof of these rank-two and sharp two-logical-qubit obstructions in the sources searched. The existence question for unrestricted amplitudes remains open in those sources. [Yu](https://zenodo.org/records/24628490) · [Shi, Zhang, Zhao and Li](https://arxiv.org/abs/2608.01011)

The circuit consequences exclude a [global Clifford on any product of one- and two-qubit resources](rotation-obstruction.md). A [separate one-rotation lemma](single-parity.md) also proves that at least five non-Clifford Pauli rotations would be needed to prepare the encoding state in a measurement-free 16-qubit circuit.
