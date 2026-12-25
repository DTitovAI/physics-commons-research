# A finite strip criterion for exact torus equality with virtual symmetries

[Physics Commons PC-15812](https://openrsi.foundation/openrsi-physics/commons/p/PC-015812/)

## 1. Result and input convention

Here is one broad class for the alternative in [PC-15812](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15812). Use complex algebraic entries and finite local presentations. These are unnormalized vectors. Use unnormalized virtual pairs and the same site basis and lattice directions for comparing the two outputs. A presentation describes **one uniform tensor**. All auxiliary data can be checked without a second tensor.

**Theorem.** Take the following cores, allowing different choices for the two inputs.

1. All normal tensors, presented with an injective square size.
2. Finite-group injective tensors for arbitrary finite groups with semi-regular virtual representations, including arbitrary injective physical filters on the invariant subspace. A finite blocked version is allowed as specified in Section 5.
3. An ordinary tensor with finite matrix-product data passing the single-tensor identities of Section 6.
4. Finite, locally flagged direct sums of these cores, as described at the end of Section 6.

Allow any fixed finite sequence of translation-invariant layers of invertible local gates on disjoint registers within each layer, as specified below. In particular the resulting class contains all semi-injective PEPS in the plaquette presentation of Molnár et al. Membership of a presentation is decidable. Equality on **every square torus**, including all scalar factors, is equivalent to the finite local identities in Section 4. This applies across the different types, virtual dimensions, groups, block sizes and circuit depths. The class is strictly larger even at the level of state families.

A normal-block witness can be found by trying squares in increasing order on a promised normal input. More generally, if only a bare tensor promised to admit such a presentation is given, enumerate the finite algebraic data and check the local tensor identity with the input. This halts on the promise. We do not assert that this unbounded search recognizes nonmembership of an arbitrary bare array. The decidable domain here consists of finitely presented PEPS, as when one gives a plaquette state and an on-site filter. Section 7 also gives a version using only format bounds as side information. No maximality or general solution for arbitrary MPO-injective tensors is claimed.

## 2. Finite strip identities

All the tests below use a simple type of tensor diagram. A finite number of arms are indexed by $1,\ldots,m$, with bounded cross sections, fixed end pieces and fixed connections at their ends. The interior cells repeat, allowing a fixed period. The end pieces can depend on the residue of $m$. Matched coordinates across different arms may be joined. Reversed reading of an arm is implemented by transposing the transfer order, so the convention for opposite sides is the same spatial coordinate. A bounded offset to an index is allowed by passing the corresponding indices through a bounded number of cells. Equivalently, after grouping the arms, all connections across any longitudinal cut are in a fixed finite-dimensional space and a fixed cell repeats. These descriptions, the initial threshold and periods are finite data. Arbitrary length-dependent tensors are excluded.

For clarity, the free indices of a strip map are grouped at the same coordinates as the sites or legs they describe. A matrix product form in this order, with finite end tensors and a periodic list of cells, suffices as the syntax for any supplied auxiliary map. Sums, composition on aligned legs and tensor products are implemented by direct sums and tensor products of the finite index spaces. Closing the ends in any fixed way gives a finite linear functional on transfer matrices. Leftover bounded cells can always be absorbed at the ends.

**Finite test.** To check $F_m=0$ identically, form the scalar $\|F_m\|_F^2$ by closing the free legs against the conjugate diagram. For each residue, after absorbing end pieces it has form

$$
 f_j=\ell(T^j),\qquad j=0,1,\ldots
$$

where $T$ is the transfer through one full period of all the grouped arms. Here $\ell$ is a fixed linear functional on matrices. With several terms take a direct sum, including all cross terms. If $T$ has size $d$, check $\ell(I),\ldots,\ell(T^{d-1})$ for zero. Cayley–Hamilton proves sufficiency. Equivalently check annihilation of the span generated from $I$ by multiplication with $T$. Any initial exceptional lengths are tested directly. These are finite tensor-level identities with no infinite-size oracle.

In the geometry used below two opposite disk sides abut opposite faces of the **same** strip, at matching coordinates. Fold the left and right sides into one arm and the bottom and top into another. Group corresponding cells of these two arms. A perimeter MPO traverses two sides backwards, which only reverses the order of its auxiliary indices there. The four corners, strip intersections, cyclic closing bonds and a bounded change of side length require only end tensors. This explains why the finite test applies even though the original vector lives on a two-dimensional torus.

## 3. What a single core must supply

Use coordinates $0,\dots,L-1$ in both directions. For $L=m+w$ keep the square $D_m=[0,m-1]^2$ and call its complement $C_m^w$ the cross. It consists of two $m\times w$ arms up to rotation and a $w\times w$ junction, with periodic identifications. The $4m$ bonds cut by the square do not depend on $w\ge1$. Let $D_m$ also denote the map from these legs to the disk spins and $G_m^w$ the map from the other ends to the cross spins, in matched leg order. Thus

$$
 \psi_{m+w}=\sum_i D_m|i\rangle\otimes G_m^w|i\rangle.
$$

Here and below transpose means ordinary transpose in these pairing bases. The boundary vectors available to the cross span $\operatorname{im}D_m^T$. In particular conjugating this space by mistake can change the criterion.

For all sufficiently large $m$ require the following computable strip descriptions.

* A map $Q_m$ onto $\operatorname{im}D_m^T$ in the boundary space.
* For some fixed $w$, a map $U_m$ from the cross spins to the enlarged cross spins satisfying
$$
 (U_m G_m^w-G_m^{w+1})Q_m=0. \tag{1}
$$

Thus $I_{D_m}\otimes U_m$ takes the old vector to the new one. This holds even for a singular map or a zero vector. The extra row and column are appended at the high ends of the coordinates, leaving the disk labels unchanged. One may use any larger **fixed** width by adjoining identities on the additional old spins, viewing the original growth as supported on the outermost cross. This padding is exact on the vector. The old disk size in the original growth formula then differs by a fixed offset.

## 4. The pair criterion

First suppose the inputs are cores. Lift their two growth operations to a common width $W$ and write $U_A(L),U_B(L)$ for their maps on that cross. For $m=L-W$, check the following conditions.

1. For all sizes through a fixed $L_0$, the two usual contractions agree in the physical basis. Choose $L_0$ large enough for both growth operations and the disk description below, and absorb all finite end exceptions. This seed test can be done with three scalar contractions per size using the squared norm of the difference.
2. Apply the finite test of Section 2 to the strip identity
$$
 [U_A(L)-U_B(L)]G_{A,m}^{W} Q_{A,m}=0,\qquad L\ge L_0. \tag{2}
$$

Only the **first** core supplies the last two factors. Indeed applying the difference of the growth operations to the first state gives the zero vector precisely when the difference vanishes on all columns of $G_{A,m}^{W}D_{A,m}^T$, equivalently on the columns in (2). If the states agree at $L$ this is exactly equality at $L+1$. This proves necessity and sufficiency by induction. No cancellation of a normalization, overlap phase or chosen topological-sector coefficient was used. No transfer matrix with a cross section growing with the torus size appears in (2).

**Dressing.** A layer consists of translates of a fixed invertible gate on a finite pattern of labelled subregisters, with pairwise disjoint register supports. Use each register type at most once in the pattern, so this works also with periodic identifications at small sizes. Allow on-site invertibles, changes of on-site factorization between layers and regrouping in fixed bases. Write $V_L$ for the circuit of an input. This is a uniform PEPS construction: expand gates in local matrix units, factor their finite coefficient arrays along fixed tree paths, and route the auxiliary indices by identities through nearest-neighbour bonds. Stack the layers and fuse parallel indices. Even when paths wrap, distinct slots keep the wires separate. For the on-site tensor representation one can simply verify this finite compilation, or supply each finite gate decomposition and check it by contraction.

On the dressed state use
$$
 \widetilde U(L)=V_{L+1}(I\otimes U_m)V_L^{-1}.
$$

This is still supported on a bounded cross, with an identity on its complementary disk. To see it, conjugate one layer at a time. Outside the current cross enlarged by the gate range, the new and old gates have identical supports and cancel in inverse pairs. Gates wrapping the periodic seam also touch the **low** ends of the coordinates. Include bounded margins at both ends and center the remaining square by a common relabelling. The row and column are still inserted at the original seam. All surviving gates make a bounded strip network. A sum of the finitely many gate ranges with a fixed extra margin suffices. In particular one need not undo a filter over the area of a disk.

Use the dressed states in the seed test. To test the step on the first core, form
$$
 F_L=V_{A,L+1}^{-1}\big[\widetilde U_A(L)-\widetilde U_B(L)\big]V_{A,L}.
$$
The same cancellation, now layer by layer in reverse order, strips off the interior even in the second term. Use a common wider cross containing all margins, with its matched disk in the old and new lattices. In (2) replace the bracket by the remaining cross map of $F_L$ and take $G,Q$ of the first undressed core for this smaller disk. The cross geometry is a periodic translation of the previous one, with at most bounded shifts of the junction. The conjugating circuits are invertible, so the same induction applies.

## 5. Supplying the maps

**Normal case.** Given an injective size $r$, the disk is injective for $m\ge r$ by taking unions of translates ([Molnár et al., Lemma 4](https://arxiv.org/abs/1804.04964)). Equivalently check full rank on all rectangles with each side in $[r,2r-1]$. Every larger rectangle tiles by these, and disjoint injective blocks remain injective on exposing the unpaired legs since adjoining fixed Bell vectors is injective. Use $Q_m=I$. At $w=r$ tile the cross arms using repeated lengths $r$ and one end length $r+(m\bmod r)$, and use one junction block. Apply block left inverses, then contract each internal block bond with a dual functional taking value one on its Bell vector. This gives a strip left inverse $H_m$ of $G_m^w$. Take $U_m=G_m^{w+1}H_m$. In particular the criterion works for all residues, including sizes coprime to the block length. We need no computable upper bound on the first injective square from the virtual dimension.

**Finite groups.** Orient bonds right and up. Use unitary semi-regular representations $u_g$ on outgoing legs and $\bar u_g$ on the corresponding incoming legs. The two directions may differ. Semi-regular means containing every irreducible. Equivalently the matrices $u_g$ are linearly independent, directly testable by rank. A core block $B$ satisfies
$$
 B P=B,\qquad L_B B=P,\qquad
 P=|G|^{-1}\sum_g R(g),
$$
where $R$ is the product of these leg actions and $L_B$ a local left inverse on the invariant sector. This is the finite-group construction of [Schuch, Cirac and Pérez-García, Lemma 4.6 and Definition 5.1](https://arxiv.org/abs/1001.3807). One site suffices. Alternatively give a scale $r$ and check these conditions on each rectangle used in the normal tiling, with the same leg actions and each exposed leg retained. This only involves finitely many rank and symmetry tests.

For any connected tiling of such blocks write $\Gamma$ for the contracted map with boundary and $P_\partial$ for the single simultaneous group average on that boundary. The Bell pairs are invariant, so $\Gamma P_\partial=\Gamma$. We construct $H\Gamma=P_\partial$. Apply all $L_B$. In the expansion of the resulting averages, on an internal bond joining two blocks with elements $g,h$ the vector is
$$
 (u_g\otimes\bar u_h)|\Omega\rangle
   =\operatorname{vec}(u_g u_h^\dagger)
$$
in row-first order. By linear independence choose a cap taking value $\delta_{k,e}$ on $\operatorname{vec}(u_k)$. Hence the surviving group labels coincide on every connected component, even on a cross with handles. With $b$ blocks multiply by $|G|^{b-1}$ to recover the average. The scalar is a product of local factors with one overall correction. This proves the asserted inverse without choosing or summing extra handle labels.

Apply the construction to the disk to get $Q_m=P_{\partial D}^T$ by transposing both identities. It is an MPO with one constant group label. Apply it separately to the cross to get $H_m$. Since the boundary actions for both cross widths coincide,
$$
 G_m^{w+1}H_mG_m^w=G_m^{w+1}P_{\partial C}=G_m^{w+1}.
$$
Here invariance at width $w+1$ follows from the same tiling rule. The inverse construction has bounded width on the old cross. This proves (1) for nonabelian as well as abelian groups and arbitrary allowed physical filtering.

**Semi-injective case.** In [Molnár et al., Definition 1 and Eqs. (14)–(15)](https://arxiv.org/abs/1706.07329), place a four-body resource on each plaquette and apply an invertible map on each site. Start with the product tensor with four zero registers per site. An invertible gate with first column equal to the resource prepares that vector exactly. Use a different register type at every corner. All translates are disjoint as register operations. The second layer is the on-site map. This includes any given finite MPS splitting of the resource by using that splitting in the first-column contraction. No Schmidt-rank assumption on a two-versus-two split is needed.

## 6. A more general, finitely verifiable MPO condition

Here is a way to accept other virtual supports without having to classify their symmetry. Give $m_0,w$, strip templates for $Q_m,U_m$, and the auxiliary template $S_m$ below. Check (1) by Section 2. It remains to certify the disk images using finite data.

Write $T_m$ for the one-site-thick shell between squares of sides $m$ and $m+2$, as a map from the outer legs to the inner legs and shell physical spins. Choose tensor order so that
$$
 D_{m+2}=(D_m\otimes I)T_m,\qquad K_m=T_m^T(Q_m\otimes I).
$$
Test $Q_m^2=Q_m$ and
$$
 Q_{m+2}K_m=K_m,\qquad K_m S_m=Q_{m+2}. \tag{3}
$$
The second map $S_m$ goes from the outer boundary space to the domain of $K_m$. All are strip identities. At $m_0,m_0+1$ check $\operatorname{im}Q_m=\operatorname{im}D_m^T$ by matrix ranks. If that equality holds at $m$ then $\operatorname{im}D_{m+2}^T=\operatorname{im}K_m$, which (3) makes precisely $\operatorname{im}Q_{m+2}$. This proves the disk assertion by induction for both parities. These optional data do not presume any equivalence between two candidates. They check individual growth and single-disk support. No statement that all MPO symmetries automatically furnish such data is needed. The group case was obtained directly, independently of (3).

**Flagged direct sums.** One can take a finite list of cores, take the direct sum on every virtual edge and allow a nonzero tensor only for four equal sector labels, with the output in the corresponding physical direct summand. On any connected region with internal bonds the label is constant. The disk row space is the direct sum of the homogeneous boundary spaces because the physical labels distinguish the blocks. Use the sum of the corresponding embedded $Q_m$ with zero on mixed words. On the cross select the common physical label, apply its growth map padded to the largest width and output the same label everywhere on the new cross. The selection is a constant-label MPO. Formula (1) follows separately in each summand. This includes coexistence of symmetry-breaking labels and topological sectors. A subsequent invertible layer may make the physical labels nonorthogonal. There is no assumption of linear independence between the outputs of the **two different** presentations being compared.

## 7. Decidability and strict enlargement

All rank checks, finite gate identities, seed contractions and transfer-span tests terminate over algebraic numbers. The optional MPO data are matrices and finite integers, with explicit cell layouts as in Section 2. A claimed presentation with invalid shapes, incompatible legs or failed identities is rejected. In place of supplied entries one can give only finite bounds on the discrete formats (numbers of layers, ranges, dimensions, thresholds, periods, groups, block sizes and end pieces). For each of finitely many formats, local compilation and every required identity reduce to finite polynomial equalities and inequalities in real and imaginary parts. Indeed transfer dimensions depend on formats alone, ranks use minors, and inverses can be given as variables with matrix equations. Real closed field decision and sample-point algorithms give a membership test and an algebraic witness when feasible. This extra version uses no oracle about eventual injectivity. The basic algorithm on supplied presentations only needs finite tensor arithmetic, group table checks and linear algebra. Complexity can be very large.

For strictness take the binary loop tensor that copies four virtual bits if their sum is even, and vanishes otherwise. It belongs to Section 5 for the two-element group with representation $\operatorname{diag}(1,-1)$. On a torus its state is the equal sum of even edge configurations, with each edge bit copied at both ends. These configurations have four winding parities, distinguished by intersection modulo two with two dual cycles. All four are realized by adding horizontal and vertical cycles.

For every fixed contractible patch and sufficiently large torus, the four equal sums restricted to the individual winding classes are mutually orthogonal **on the full torus** and each has local support contained in that of the total sum. In fact the reduced cross terms vanish: a nonzero term would require configurations identical on the exterior, whose difference is a cycle supported inside the patch and cannot change homology. Thus local support constraints of any fixed range have a common space of dimension at least four.

In contrast, a normal tensor on large tori divisible by its blocking length is uniquely fixed up to scalar by bounded local supports. Block it, restrict each block to its image and undo the block map. On each neighbouring pair the resulting support requires the shared product of Bell pairs, since the support lies in the open pair image. These constraints fix all bonds. A semi-injective presentation has the same uniqueness by undoing its on-site maps on every plaquette and requiring the four relevant slots to lie on the resource line. For invertible changes outside a patch the local column space is unchanged, which justifies these support arguments for nonunitary maps as well. Either type of representation for the loop family would contradict the four-dimensional lower bound on arbitrarily large common sizes. This establishes strict enlargement.

## 8. Scope relative to previous criteria

This answers the broad-class option of [the square-torus question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15812) with an effective local presentation. There is important prior work on the bare group case. [Garre Rubio, Chapter 2, Theorem 2.1](https://www.icmat.es/Thesis/2019/Tesis_Jose_Garre.pdf) gives a gauge conclusion for two $G$-injective tensors under all-size equality. We claim no first theorem for that subclass. The construction here allows different presentations on the two sides, including invertible dressing across sites and more general certified supports, with a test using only the square sequence. The motivation is [Cirac, Garre-Rubio and Pérez-García, Questions 10–11](https://arxiv.org/abs/1903.09439). The check uses neither equality on all graphs as in [Acuaviva et al., Section 4.4](https://arxiv.org/abs/2209.14358) nor equality on open-boundary state data as in [Delcamp and Kjær](https://arxiv.org/abs/2611.12658). [#6581](https://github.com/OpenRSI-Foundation/physics-commons/issues/6581) deals with an overlap hypothesis for normal states. Here the main step is transporting **exact** equality through a handle-bearing complement and testing the difference using the row space of just one disk. The witness scale convention is explicit in view of [the tensor Wielandt result](https://arxiv.org/abs/1811.05502) and the effectiveness issue in Question 5 of the 2019 survey. The optional support test is motivated by [MPO-injective PEPS](https://arxiv.org/abs/1409.2150). The result gives an equality criterion, without a classification of all gauges, phases or topological orders.
