# Which reversible interactions can a classical register control?

**Denis Titov, Independent researcher.** Written partial answer to [PC-7068](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7068).

## Result

Consider a classical register with \(m\ge2\) labels and a complex quantum system with \(d\ge2\) levels. Allow full local effects and all common unitary controls. If all register permutations are local controls, **any reversible gate giving different unitary rotations on two branches, up to global phases, generates arbitrary independent unitary rotations on every branch**, together with the local controls. This is exact generation. There are only two continuous control possibilities in this setting. The classification below also gives all disconnected extensions, including an additional discrete source of correlation specific to qubits.

More generally, fix any \(P\le S_m\) as the required pure register operations. The continuous controls are specified by a partition of the labels invariant under the permutations induced by the joint group. Within each block the same unitary must act, and different blocks can be controlled fully independently. The classification includes joint gates which permute labels in ways unavailable as stand-alone register operations. It applies also to nontransitive \(P\).

## State space and reversible maps

Under local tomography a vector is an \(m\)-tuple \((\rho_1,\ldots,\rho_m)\) of Hermitian matrices. Testing one classical label and every quantum effect forces each \(\rho_i\) to be positive, with \(\sum_i\operatorname{Tr}\rho_i=1\) for normalized states. Conversely every such tuple is the convex combination of deterministic labels with conditional quantum densities. Hence the composite is unique. Its pure states form \(m\) disjoint connected copies of \(\mathbb{CP}^{d-1}\). A reversible affine map permutes these components and their convex hulls, and restricts on each hull to a reversible affine map of quantum density matrices. By the finite-dimensional Kadison state-space theorem the latter is either unitary conjugation or unitary conjugation after transpose. Conversely these operations and sector permutations preserve the states and allowed probabilities. Thus the full reversible group is \(J^m\rtimes S_m\) with \(H=PU(d)\), \(J=H\rtimes\langle\tau\rangle\), and \(\tau(\rho)=\rho^{\mathsf T}\). [Kadison](https://nsoum.github.io/misc/collected-works-of-kadison/1960s/1965_TransformationOfStatesInOPeratorTheoryAndDynamics.pdf) · [Finite-dimensional formulation](https://arxiv.org/abs/0802.2019)

Let \(G\) contain diagonal \(H\) and pure \(P\), with permutation image \(P\). Define \(K=G\cap J^m\). Then \(G=K\rtimes P\), and \(K\) is \(P\)-invariant. Write \(H^\Pi\) for the tuples in \(H^m\) constant on each block of a partition \(\Pi\), and similarly for \(J^\Pi\). A binary linear code is a linear subspace over \(\mathbb F_2\).

**Classification.** Choose a \(P\)-invariant partition \(\Pi\).

* For \(d\ge3\), choose a \(P\)-invariant binary code \(C\) on the blocks. Then \(K\) consists of all tuples in \(J^\Pi\) whose signs (unitary or antiunitary, one bit per block) belong to \(C\).
* For \(d=2\), use the central involution \(s(\rho)=\operatorname{Tr}(\rho)I-\rho\). Choose a \(P\)-invariant binary code \(C\) on the individual labels. Then
  \[
  K=\{\,(h_{[i]}s^{c_i})_{i=1}^m:\ h_D\in H\text{ for each }D\in\Pi,\ c\in C\,\}.
  \]

Every listed group is admissible. The partition and code are recovered from the action in labeled coordinates, giving the classification up to simultaneous relabeling. If full local quantum reversibility including transpose is required, keep exactly the groups permitting the all-ones sign word. If every operation must act completely positively on arbitrary external quantum references, keep the zero-code families. The transpose and qubit inversion entries use the positivity requirement of the problem.

## Proof of completeness

1. **The unitary subgroup.** Put \(K_u=K\cap H^m\). It contains diagonal \(H\). The group \(H=PU(d)\) is centerless, nonabelian and simple even as an abstract group. For the last fact, a nontrivial normal subgroup contains some noncentral \(a\). It contains all commutators of \(a\) and their conjugates. The tangent images at the identity of the associated commutator maps contain \(\operatorname{im}(I-\mathrm{Ad}_a)\) up to sign or conjugation. Conjugates of this nonzero space span the full simple Lie algebra. A finite product of conjugated commutator maps therefore has surjective differential at the identity and image containing a neighbourhood of the identity in \(H\). The normal subgroup contains this neighbourhood and equals the connected group. This avoids a closed-subgroup assumption.

   Any subgroup of \(H^m\) containing diagonal \(H\) equals \(H^\Pi\) for a partition \(\Pi\). Project to \(m-1\) coordinates and use induction on that image. The kernel supported on the last coordinate projects to a normal subgroup of \(H\), since the last coordinate projection is surjective. If that kernel is \(H\), the last coordinate is independent. If trivial, the subgroup is the graph of a surjective homomorphism \(H^{|\Pi'|}\to H\). Factor images are normal in \(H\) and mutually commute. Exactly one is nontrivial, since \(H\) is nonabelian and simple. The diagonal condition forces its map to be the identity on \(H\), attaching the last coordinate to that block. This proves the assertion beginning with \(m=1\). Equality of coordinates throughout \(K_u\) recovers the partition, so \(P\)-invariance of \(K_u\) implies \(P\)-invariance of \(\Pi\).

2. **The centralizer.** An element of \(J\) commuting with \(H\) sends every pure projector to a pure projector fixed by its unitary stabilizer. For \(d\ge3\) only the original ray qualifies: its orthogonal complement has dimension at least two and the stabilizer acts there by the full unitary group. Transitivity gives the identity. For \(d=2\) the orthogonal ray is also fixed, and the map interchanging each pure ray with its orthogonal complement is precisely \(s\). It commutes with \(H\), is antiunitary on rays, and \(J=H\times\langle s\rangle\).

3. **Disconnected extensions.** \(K_u\) is normal in \(K\). Normalizing \(H^\Pi\) from inside \(J^m\) requires \(k_i,k_j\) to induce the same conjugation of \(H\) when \(i,j\) lie in the same block. Their relative map centralizes \(H\). For \(d\ge3\) they are identical, so \(H^\Pi\subseteq K\subseteq J^\Pi\). Modulo \(H^\Pi\) this gives precisely the indicated code and its entire inverse image. For \(d=2\), the \(H\)-part of each \(k_i\) is constant within each block. Multiply it out with \(H^\Pi\); the remaining signs form the indicated code on labels. Conversely each listed choice is a \(P\)-invariant subgroup containing the specified local operations.

4. **Detecting interaction.** A product on more than one occupied label assigns the same conditional quantum state to each. Distinct reversible maps act differently on some input density, producing a correlated joint state when both labels have positive probability. Thus a group in the list is interacting exactly when \(|\Pi|\ge2\), or when \(d=2\) and \(C\) contains a nonconstant word. Every such correlation is classical–quantum and every joint state is separable across the register.

## Explicit list for all label permutations

For \(P=S_m\), an invariant partition is either one block or the partition into singletons. Any related distinct pair can be taken to any other ordered distinct pair. The permutation-invariant binary codes on \(m\) labels are zero, repetition (constant words), the even-parity code, and the entire space. A nonconstant word and its transposition sum to a word supported on two labels, so permutations generate the whole even-parity code. A code containing even parity either equals it or is the full space. For \(m=2\) repetition equals even parity.

| number of labels | quantum levels | distinct groups with fixed local controls | interacting groups |
| --- | --- | ---: | ---: |
| \(m=2\) | \(d=2\) | 6 | 4 |
| \(m=2\) | \(d\ge3\) | 5 | 3 |
| \(m\ge3\) | \(d=2\) | 8 | 6 |
| \(m\ge3\) | \(d\ge3\) | 6 | 4 |

With unitary branches only, the two groups for every \(m,d\ge2\) are common control on every label and arbitrary independent controls. The latter is the only interacting group. Hence one nonconstant tuple of unitary branches, arbitrary common unitaries, and all permutations generate the full group of unitary branches exactly.

## All extensions when the joint gate can induce additional permutations

Drop the assumption that pure register permutations in \(P\) exhaust those induced by \(G\). This paragraph classifies **every** intermediate group between the required local controls and \(J^m\rtimes S_m\). Choose a partition \(\Pi\), a group \(P\le Q\le\operatorname{Stab}(\Pi)\), and the following finite data:

* Set \(V=\mathbb F_2^\Pi\) for \(d\ge3\), and \(V=\mathbb F_2^m\) for \(d=2\). Choose a \(Q\)-invariant subspace \(C\le V\).
* Choose a function \(f:Q\to V/C\) such that \(f(qr)=f(q)+qf(r)\) and \(f(p)=0\) for all \(p\in P\).
* The joint maps over permutation \(q\) are precisely the maps in the normalizer described below whose sign vector modulo \(C\) equals \(f(q)\).

To prove this, \(K_u=G\cap H^m=H^\Pi\) is normal in \(G\). Two labels are in the same block precisely when their entries are the identity simultaneously for every tuple in \(K_u\). Coordinatewise conjugation preserves that property, so any induced permutation must stabilize the partition. All pure permutations stabilizing the partition normalize \(H^\Pi\) in the ambient group. Removing such a permutation from an element of the ambient normalizer leaves exactly a tuple of the type determined by step 3 above: \(J^\Pi\) for \(d\ge3\), and \(H^\Pi\times\langle s\rangle^m\) for \(d=2\). Consequently the ambient normalizer modulo \(H^\Pi\) is \(V\rtimes\operatorname{Stab}(\Pi)\).

In this finite group let \(C\) be the signs over the identity permutation in the image of \(G\). Conjugation makes \(C\) invariant under \(Q\). Signs above each \(q\in Q\) form exactly one coset \(f(q)\) of \(C\). Multiplication gives the displayed formula, and inclusion of each pure \(p\) gives \(f(p)=0\). Conversely the cosets of any such function form a subgroup: the identity condition holds, and the rule for products and \(q^{-1}\) supplies closure under products and inverses. Its full preimage realizes the data and has exactly \(H^\Pi\) as its intersection with \(H^m\). The data can all be recovered in labeled coordinates. Register relabeling transports them simultaneously. A change of quantum basis acts identically on all branches, leaving the block and sign classification unchanged.

The problem requires containment of the specified local operations. If they should also exhaust the pure register operations in \(G\), impose \(f^{-1}(0)=P\). Diagonal antiunitary control is present precisely when \(C\) contains the all-ones word.

If \(\Pi\) has at least two blocks, the independent unitaries already create correlations. With one block and \(d\ge3\) all branch maps are identical for each fixed joint operation. With one block and \(d=2\), there is an interaction precisely when some coset \(f(q)\) contains a nonconstant sign pattern. Requiring completely positive extensions to arbitrary quantum ancillary systems restricts this general parametrization to \(C=0,f=0\). In particular if all branch maps are unitary, every induced permutation also has a pure lift in \(G\).

An example shows why the extra cosets matter. For two labels and a qubit take \(P=\{1\}\) and the gate applying opposite signs on the two branches and interchanging the labels, \(g=(s,I)(12)\). Then \(g^2=(s,s)\). Together with diagonal \(PU(2)\) this gives a group whose maps preserving both labels always act identically on the qubit, yet \(g\) itself creates a correlation. Here \(Q=S_2\), \(C\) is the repetition code, and \(f((12))\) is the class of \((1,0)\). This example uses the full positive reversible state-space symmetry of a qubit.

## Comparison and scope

[Al-Safi and Richens](https://arxiv.org/abs/1508.03491) established the role of classical sectors and the existence of controlled reversible maps. The unitary subgroup proof is the diagonal-containing case of the classical structure theorem for subdirect products of nonabelian simple groups, often called Scott's lemma. Combining it with the sign and permutation extensions, including the qubit exception, determines all the intermediate joint control groups and the generation consequence in this family. [Scott, appendix](https://doi.org/10.1090/pspum/037/604599)

[Jacob Damböck, submission #425](https://github.com/OpenRSI-Foundation/physics-commons/issues/425) already obtained an unequal-ball no-interaction theorem even for disconnected joint groups and noted a one-bit controlled-rotation example. Our [supplement](balls.md) gives an alternative argument for its connected case. The separately claimed result here is the classification for classical–quantum systems. Other local state spaces in the general problem remain open here. We request mathematical review of the written proof.
