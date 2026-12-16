# 4. Point sectors and their detection

This continues [the circuit proof](proof.md). We use bulk finite excitation patterns modulo finite operators, as in the Abelian stabilizer setting of [Ruba and Yang](https://arxiv.org/abs/2204.06023) and [Wickenden et al.](https://arxiv.org/abs/2412.14320). The following computation includes both kinds of defects.

### Algebra used here

Write \(M^*=\operatorname{Hom}_R(M,R)\) and
\(\mathcal D M=\overline{\operatorname{Ext}^2_R(M,R)}\), where the bar reverses translations. We use the long exact Ext sequence and these elementary special cases.

* Each \(B_i\) has Ext only in degree two by the two-difference Koszul resolution of Section 2, with \(\mathcal D B_i\simeq B_i\) (reverse the Laurent variable). This also applies to \(L_i=(t_i^N-1)B_i\), a copy of \(B_i\) lying in \(A\).
* For any finite \(R\)-module \(E\) choose \(m\) so \(mT\) acts trivially. The three coordinate differences \(x^m-1,y^m-1,z^m-1\) are regular successively even for composite \(n\), since each is monic in a fresh variable with invertible constant. Write \(P=D[T/mT]\). Then \(\operatorname{Ext}^j_R(E,R)=0\) for \(j<3\), and the barred third Ext is naturally the dual \(E^\vee=\operatorname{Hom}_D(E,D)\) with inverse translation action. Indeed the Koszul resolution of \(P\) has dual cohomology just \(P\) in degree three. The change of rings calculation is obtained by applying \(\operatorname{Hom}_R(P,-)\) to an injective resolution of \(R\), then taking Hom from a free \(P\)-resolution of \(E\). The first complex has injective \(P\)-terms by adjunction. Taking cohomology in either order gives the stated vanishing and degree-three \(\operatorname{Hom}_P(E,P)\). Evaluation of the identity coefficient identifies the latter with the \(D\)-dual, with inverse \(f\mapsto [e\mapsto\sum_{g\in T/mT} f(g^{-1}e)g]\). Use the same \(m\) in each finite diagram. This dual is exact on finite modules and preserves cardinalities by finite Abelian duality, identifying \(D\) with the \(n\)th roots of unity.

In particular \(\operatorname{Hom}_R(A,R)=\operatorname{Ext}^1_R(A,R)=0\) by \(0\to A\to B\to C\to0\). The shift checks have no finite relations, and the kernel of the dual map from \(F_1^*\) to \(K^*\) is the image of \(F_0^*\) by degree-one vanishing. Together with the full clock kernel this gives local exactness in both Pauli sectors.

### Syndrome calculation

A shift-check violation pattern modulo local clocks is \(F_0/\eta F_1=A\). For the flux checks the consistent finite patterns are \(\overline{K^*}\). Indeed assign to each generator the polynomial of its translated violation values, using the involution on translations. The finite check identities are exactly the conditions that this assignment define a functional on \(K\). Every consistent character can be produced by a possibly infinite Pauli configuration. Extend its character on the group of finite stabilizers to the group of finite Pauli labels by divisibility of the circle group. It still takes values among \(n\)th roots, and the sitewise Pauli pairing is perfect. Finite operators identify precisely the corresponding Pauli equivalences by expansion in a Pauli basis.

Quotienting by shifts of finite support gives
\[
 S=A\oplus \overline{\operatorname{coker}(F_1^*\to K^*)}
   =A\oplus \mathcal D A. \tag{2}
\]
The second equality is dimension shifting through the two short exact sequences with middle terms \(F_1,F_0\). We use the following two consequences of the finite-module calculation:
\[
 0\longrightarrow\mathcal D B\longrightarrow\mathcal D A
  \longrightarrow C^\vee\longrightarrow0,\qquad
 \mathcal D A\hookrightarrow\bigoplus_i\mathcal D L_i . \tag{3}
\]
The second arrow is restriction by the inclusions of \(L_i\). Its kernel vanishes since \(A/\bigoplus_i L_i\) is finite. In the following, the \(i\)-profile of a sector means its projection in \(B_i\) and its restriction in \(\mathcal D L_i\). These may have several components.

### Mobility and statistics

The translation stabilizer of a sector is exactly the intersection of \(\ker h_i\) over its nonzero profiles. A nonzero finite Laurent sequence cannot be fixed by a nonzero shift, including over \(D\) with zero divisors. Conversely equality of sector classes gives a finite transporter by definition and it can be repeated. This also controls movement with bounded-diameter, changing endpoints. There are only finitely many recentered local syndromes of a given diameter. If one fixed class can be realized near a sequence of sites, the heights of those sites in every nonzero profile must remain bounded. Thus a mobile plane requires support in one orientation, and every such orientation occurs by \(L_i\). No additional planon orientation occurs.

We next prove that support is precisely the set detected by planon statistics.

1. A nonzero electric \(i\)-profile can be translated until one of its nonzero coefficients is in residue \(N\). The coefficient in the \(f_N\) summand of (1) is the old residue-\(N\) coefficient. A toric loop in that layer detects the charge.
2. The dual calculation under blocking is natural. On a finite free module the map from the old dual to the blocked dual sends \(\ell\) to \(\rho\ell\). This is a bijection because monomial residues have inverse residues for the pairing \(\rho(xy)\). Apply this natural identification to a free resolution with finitely generated terms. It commutes with precomposition and the bar. Thus it also identifies barred Ext and all restriction maps. If the magnetic restriction on \(L_i\) is nonzero, its blocked restriction is nonzero on some summand
\[
 t_i^a(t_i^N-1)D[t_i^{\pm b}],\qquad 0\le a<b,
\]
in some plane orbit. This follows by splitting the domain \(L_i\) itself. Translate by height \(-a\). The displayed inclusion then becomes exactly the \(f_N\) inclusion from (1). Concretely the involuted dual action of \(X^{-v}\), \(h_i(v)=a\), is precomposition with \(X^v\) before restricting, so this argument uses no assumed unit translation symmetry of the blocked circuit. The nonzero magnetic layer charge is again detected.
3. The detecting loops in both arguments have ordinary toric mutual phase \(e^{2\pi i c/n}\ne1\) for some nonzero coefficient \(c\), by choosing the complementary unit species. Conjugate them back by the circuit and undo the translation. Finite depth thickens strings by a bounded amount and preserves their commutators. Their endpoint sectors remain planons parallel to the same plane. Product ancillas have trivial sectors.
4. Conversely fix a planon of orientation \(i\) and a sector with zero \(i\)-profile. Braiding it against the translates of this planon gives a sequence of exponents in \(D\) indexed by height. Tangential translations fix the planon by the stabilizer calculation. The sequence is finitely supported by locality. In detail the planon can be moved by repeating fixed finite Pauli transporters along two independent tangents, so arbitrarily large rectangular loops fit in a fixed-width slab. A closed loop is a finite stabilizer up to phase by local exactness. Its decomposition may be kept within a uniformly thickened slab: for a fixed slab-width loop module, take all stabilizers supported there as a submodule of the finite free label module over the two tangential Laurent variables. It has finitely many generators by Noetherianity. Choose finite stabilizer decompositions once for those generators and translate tangentially. Far from the finite syndrome the phase relative to vacuum is therefore zero in exponent notation. Now \(\prod_{j\ne i}(X^{v_{ij}}-1)\) annihilates the sector by the profile embedding. Bilinearity and translation covariance give the corresponding product of nonzero-step differences on the sequence, up to reversing shifts. Each such difference is injective on finite sequences. Consequently the sequence was zero.

This proves planon modularity and the claimed weight rule. In particular, the argument includes the component of the magnetic sector that need not come from \(\mathcal D B\).

## 5. Weighted quotient groups

For a subset \(J\) of orientations let \(B_J=\bigoplus_{j\in J} B_j\), \(A_J=\operatorname{pr}_J A\). The electric subgroup supported in \(J\) is \(A\cap B_J\). The magnetic one is precisely the image of \(\mathcal D A_J\to\mathcal D A\). To see this use \(0\to A\cap B_{J^c}\to A\to A_J\to0\). Restriction to the first term is detected by the \(L_j,\ j\notin J\), because their sum has finite cokernel in that term. Exactness proves the assertion.

Modulo \(\mathcal D B\) the image is
\((C/\pi B_{J^c})^\vee\subset C^\vee\) by naturality of (3) for the projection \(B\to B_J\) and \(B_J/A_J=C/\pi B_{J^c}\). For a singleton \(J\), \(A_J=B_J\). The sum of all singleton magnetic groups is exactly \(\mathcal D B\). Hence for \(1\le l\le k\)
\[
 W_l\simeq
 \frac{A}{\sum_{|J|\le l}(A\cap B_J)}
 \ \oplus\
 \frac{C^\vee}{\sum_{|J|\le l}(C/\pi B_{J^c})^\vee}. \tag{4}
\]

Let \(A_0\) be the equal-total submodule. Each total means evaluation at one and summation over the plane orbits of that orientation. The dual of \(C\) is precisely the set of plane-product identities since arbitrary plane exponents act on finite profiles. In particular the equalities alone generate all relations iff \(A=A_0\), by finite duality.

If \(A=A_0\), the electric quotient is \(D\) for \(1\le l<k\). Every proper support has zero total, and the singletons already generate the whole zero-total kernel. Also \(C=D^k/D(1,\ldots,1)\); its dual consists of zero-sum vectors. Pair differences generate it, and each belongs to the corresponding pair-supported image. Thus \(W_1=D^k,\ W_l=D\) for \(2\le l<k\), \(W_k=0\), including the case \(k=2\) with empty middle range.

If \(A\subsetneq A_0\), then \(|C|>n^{k-1}\). The common total on \(A\) still surjects onto \(D\) by projection surjectivity and vanishes on each singleton. The electric quotient at weight one is finite because it kills every \(L_i\), and has order at least \(n\). The magnetic quotient there has order \(|C|\). Thus \(|W_1|>n^k\). This proves necessity.
