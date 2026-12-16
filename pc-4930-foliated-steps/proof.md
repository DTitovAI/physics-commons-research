# Foliated blocking at composite fusion exponent

Denis Titov · Independent researcher · [PC-4930](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4930)

## Two statements, with different conclusions

**Circuit theorem.** Every translation-invariant, planon-modular Lagrangian CSS code in three dimensions in the framework of [Wickenden, Welikson, Shirley, Beaudry and Hermele](https://arxiv.org/abs/2612.19382) admits a foliated fixed-point step, after a possible preliminary enlargement of the cell. The fusion exponent can be any finite integer. Neither freeness of the plane-charge modules nor an existing renormalization step is assumed. One may use stacks of ordinary toric codes of possibly different cyclic orders.

**Pairing theorem.** Every finitely generated planon-modular p-theory in the sense of [Wickenden, Qi, Dua and Hermele](https://arxiv.org/abs/2412.14320), of arbitrary finite exponent, has a foliated step after initial blocking at the level of its fusion, translation and planon-braiding data. The auxiliary summands are independent layers with nonsingular finite symmetric pairings. See [the separate argument](pairings.md). In this second result we make no inference of unitary equivalence from equality of data.

The first theorem is a statement about physical codes. It uses the CSS equivalence theorem in arXiv:2612.19382 in an essential way. The second statement applies beyond CSS as an algebraic constraint on possible counterexamples. Neither proves the general implication for arbitrary bosonic Hamiltonians.

## 1. An elementary module lemma

Write \(T=\mathbb Z^3\), and let an orientation have primitive height \(h:T\to\mathbb Z\). A module with only this transverse translation uses \(U=(\mathbb Z/n)[t,t^{-1}]\), with \(v\) acting by \(t^{h(v)}\). For a finite abelian group \(G\) of exponent dividing \(n\), write \(G[t^{\pm1}]\) for finitely supported copies indexed by the heights.

**Lemma.** Let \(M\) be a finitely generated \(U\)-module containing no nonzero finite submodule. There are maps in both directions
\[
 M\ \longrightarrow\ G[t^{\pm1}],\qquad
 G[t^{\pm1}]\ \longrightarrow\ M
\]
which are injective with finite cokernels, for a single finite abelian \(G\). They need not be inverses.

Work one prime-power coefficient \(E=\mathbb Z/p^e\) at a time by Chinese remainders. Invert the set \(\Sigma\) of Laurent polynomials nonzero modulo \(p\). Every finitely generated module killed by one member of \(\Sigma\) is finite. On each of its finitely many successive \(p\)-quotients use finite generation over the residue-field Laurent ring modulo a nonzero polynomial. Conversely, a finite module is killed by \(t^l-1\) for some \(l>0\). Thus localization is injective on \(M\). It is also injective on every finite sum of cyclic Laurent modules, by reduction at the first nonzero \(p\)-filtration degree in a putative annihilated vector.

Over \(\Sigma^{-1}U\) in this prime component, every nonzero element is a unit times \(p^j,\ 0\le j<e\). A finite presentation exists by Noetherianity. Pivot on an entry of least \(p\)-valuation and use divisibility to clear its row and column before proceeding to the next block. Thus the localized module is a finite direct sum of localized \((\mathbb Z/p^a)[t^{\pm1}]\), \(1\le a\le e\), including \(a=e\) for free summands. Take the corresponding \(G\). Embed both original modules in their common localization. Clear denominators of a finite generating list of one module relative to the other, in each direction separately. Both resulting inclusions have finitely generated cokernel which localizes to zero, hence is killed by one product of denominators. This proves the lemma.

This is a two-sided version of the cyclic envelope used in my [PC-4935 submission, Section 8](https://github.com/DTitovAI/physics-commons-research/blob/2b8156d05470e5eabb1c86f1f76f41321134ee20/pc-4935-plane-profiles/extension.md). In the present problem there is no supplied microscopic matter profile. Below we construct the outside embedding from the code's abstract plane sectors. In the pairing argument we instead put independent translates **inside** the planons.

## 2. From a general CSS code to the finite obstruction

Use the plane-charge construction in [arXiv:2412.14320, Appendix A](https://arxiv.org/abs/2412.14320) and its CSS form in [arXiv:2612.19382, Section 7](https://arxiv.org/abs/2612.19382). The point charges are \(S=S_X\oplus S_Z\). For each orientation \(a\) divide \(S\) by the charges undetectable by all \(a\)-planons, obtaining \(D_a\). The following are the structural inputs.

* There are finitely many orientations. After a common preliminary uniform restriction of translations each \(D_a\) has transverse variable \(t_a\) as above. Every nonzero plane charge has translation stabilizer of real span the corresponding plane (Proposition A.15). In particular \(D_a\) has no nonzero finite submodule.
* \(S\to\bigoplus_a D_a\) is injective by planon modularity, with finite cokernel by Theorem A.16. Finite generation is preserved by uniform restriction, since the original translation ring is finite free over the restricted one.

Choose only \(S_X\), the charges of the X stabilizers, and put \(M_a=\operatorname{pr}_a S_X\subset D_a\). Its map into \(\bigoplus_a M_a\) has finite cokernel even without choosing splittings of the plane-charge modules. Indeed for each \(b\ne a\) choose \(v_{ab}\in\ker h_b\) with \(h_a(v_{ab})>0\). Applying the product of translations minus identity over these \(b\) to a lift from \(M_a\) shows that the image contains
\[
 \prod_{b\ne a}(t_a^{h_a(v_{ab})}-1)\, M_a
\]
on that component alone. The polynomial is monic with unit constant term. Its quotient on each finitely generated \(M_a\) is finite. For a single orientation the empty product is one. Each \(M_a\) inherits the absence of finite submodules. By the outside half of Section 1 we therefore have an exact sequence
\[
 0\longrightarrow S_X\longrightarrow B=\bigoplus_a G_a[t_a^{\pm1}]
 \xrightarrow{\pi} C\longrightarrow0,\qquad |C|<\infty. \tag{1}
\]
The auxiliary \(C\) includes any discrepancy of the cyclic envelopes. It need not be the original constraint group. This distinction matters for nonfree profiles.

## 3. Splitting and the physical step

Choose \(N\ge1\) so that \(NT\) acts trivially on the finite group \(C\) in (1), and let \(b=1+N\). Restrict to \(bT\), then rename \(bv\) by \(v\). Each transverse sequence has a coarse variable \(s_a=t_a^b\) with residues \(t_a^j,\ 0\le j<b\). Retain the zero residue. For each \(j>0\) replace the injection of a coefficient \(g\in G_a\) at that residue by
\[
 g\longmapsto t_a^j g-s_a^j g .
\]
Extend by coarse translations. This is triangular with identity diagonal for any finite coefficient group. The image of each replaced copy is in \(\ker\pi\), since \(j-bj\) is divisible by \(N\) and a unit-height lattice vector exists for \(h_a\). On the retained copies the map to \(C\) is the same as before after renaming variables. In fact the actions of \(bv\) and \(v\) agree on \(C\). Taking kernels now gives
\[
 S_X[b]\ \cong\ S_X\ \oplus\
       \bigoplus_a \bigl(G_a[t_a^{\pm1}]\bigr)^{\oplus(b-1)}. \tag{2}
\]
Here brackets denote blocking after the preliminary restriction. This residue operation is the argument of Lemma 7.6 of arXiv:2612.19382 applied to cyclic coefficients. The change is to obtain (1) without assuming freeness, with the extra finite obstruction retained.

For each factor \(\mathbb Z/p^j\) of \(G_a\), take \(b-1\) stacks of the planar toric code with qudits of dimension \(p^j\). Its X-charge module is \((\mathbb Z/p^j)[t_a^{\pm1}]\): edge strings identify all equal charges within a plane and preserve the total there. Use a basis of the primitive tangent lattice on each plane, so all checks are of fixed finite range. These stacks have pointlike sector theories. Lemma 7.4 of arXiv:2612.19382 gives pointlike sector theories for the starting Lagrangian CSS code, and exact restriction of scalars preserves this property as in the proof of its Theorem 7.7. The right hand side of (2) is thus the X sector of the desired stack with the original code, while the left is that of the restructured code. **Proposition 7.5** of that paper promotes the isomorphism to stable finite-depth circuit equivalence. Its dimension padding is physical by Proposition 4.13, with product ancillas and on-site gates. Different cyclic orders cause no identification of charges of different exponents.

This proves the circuit theorem. The number of new toric stacks of order \(p^j\) in orientation \(a\) is \((b-1)\) times its multiplicity in \(G_a\). If there are no orientations then \(S=0\) by detectability and the same argument gives a trivial step. A preliminary enlargement merely specifies the representative unit cell on which the step is iterated.

## 4. A genuine nonfree case

With \(E=\mathbb Z/p^2\), the ideal \(M=(p,t-1)\subset E[t^{\pm1}]\) has no finite submodule. Its generic localization is free of rank one, but it cannot be free. At the maximal ideal \(\mathfrak m=(p,t-1)\), \(\mathfrak m/\mathfrak m^2\) has basis \(p,t-1\) over \(\mathbb F_p\), as seen by evaluation at 1 modulo \(p^2\) and differentiation at 1 modulo \(p\). This obstruction survives every blocking: the zero-residue coordinate after subtracting the other residue values at one has this same ideal in the coarse variable, with the other \(b-1\) copies free. More explicitly use \(t^i-1\) for the nonzero residue generators. Local minimal number of generators then exceeds generic rank by one.

A concrete code with X-charge module \(M\) is the full untwisted gauging with matter profile columns \(p,t-1\) in one direction, using all finite neutral relations. In this example the shifts on parallel supports can overlap. Its construction and detection follow by the direct proof in [Section 8 of the earlier work](https://github.com/DTitovAI/physics-commons-research/blob/2b8156d05470e5eabb1c86f1f76f41321134ee20/pc-4935-plane-profiles/extension.md) together with [Sections 2–3](https://github.com/DTitovAI/physics-commons-research/blob/2b8156d05470e5eabb1c86f1f76f41321134ee20/pc-4935-plane-profiles/proof.md) and [Section 4](https://github.com/DTitovAI/physics-commons-research/blob/2b8156d05470e5eabb1c86f1f76f41321134ee20/pc-4935-plane-profiles/sectors.md). These are references to my own submitted arguments and do not imply independent validation. In the one-orientation case the entire point group consists of planons. The other sector is isomorphic to the involuted Laurent dual of \(M\), by the two tangential regular differences. Over the one-variable ring that dual identifies with fractions \(q\) with \(q(p,t-1)\) in the ring, by dividing the image of \(t-1\) by \(t-1\). Equivalently \(q=f/(t-1)\) and \(pf(1)=0\), so \(f\in M\). Hence the opposite sector is also nonfree. This example tests the distinction between either-sector freeness and a finite-cokernel embedding.
