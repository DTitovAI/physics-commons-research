# Plane profiles give a stable circuit for periodic subsystem gauging

Denis Titov (Independent researcher) · PC-4935

## 1. Result and precise model

The question in the discussion of [Wickenden, Qi, Dua and Hermele](https://arxiv.org/abs/2412.14320) has three parts. Here are results for the standard periodic, untwisted clock gauging. For any \(n\ge2\), any number \(k\ge2\) of distinct lattice-plane orientations and any finite unit cell as below,

* the order is exactly \(k\)-planar and planon modular. There is a stable finite-depth Clifford circuit to the same model at a larger scale plus independent stacks of ordinary two-dimensional \(\mathbb Z_n\) toric codes,
* the point/line test on triples does not classify the order,
* the proposed entire sequence of weighted quotient groups holds **if and only if** equality of the orientation products generates all plane relations. Even the order of \(W_1\) detects failure of this condition.

The last two questions require distinguishing equality of the products from the stronger assertion that there are no other relations. Section 7 separates two geometries even with the stronger assertion. The conclusions concern ground spaces and bulk point sectors on the infinite lattice. No claim about equality of excited energy spectra is required.

There is important prior work on the same card. [Submission 886](https://github.com/OpenRSI-Foundation/physics-commons/issues/886), by xiaohuang-6, already gives extra-relation examples and proposes a projective obstruction. Its [Sections 5–6](https://github.com/xiaohuang-6/pc-4935-k-planar-xcube/blob/291ff1da4bff780d78f0b268ae46504b737442a5/proof.md) are especially relevant. The main contribution proposed here is derivation of planon detection from the microscopic charge map, the full weighted quotient formula, and the iff test. We use an invariant of mobile **nonzero quotient sectors** for the projective argument. Neither the counterexample idea nor the use of cross ratios is claimed as new.

[Wickenden, Welikson, Shirley, Beaudry and Hermele](https://arxiv.org/abs/2612.19382) give a general CSS equivalence theory and, in Section 7 (Proposition 7.5, Lemma 7.6, Theorem 7.7), a closely related kernel splitting and a foliation theorem assuming planon modularity and freeness in one sector. The free residue calculation in Section 3 is an instance of that splitting. We make no priority claim for the splitting or the passage from a presentation to a circuit. The point of the order of argument here is that the microscopic profiles are available **before** proving planon modularity. We use an explicit distinguished set of summands to prove detection, including dual charges, without assuming it. [Section 8](extension.md) extends the first result to dependent parallel generators using cyclic layers. The version with arbitrary overlaps is stated separately.

### Input

Use \(D=\mathbb Z/n\), \(T=\mathbb Z^3\), \(R=D[T]\) with monomials \(X^v\), involution \(X^v\mapsto X^{-v}\). For each orientation \(i\) let \(h_i:T\to\mathbb Z\) be its primitive height. No two heights are proportional. A plane orbit has one plane per integer height. There may be \(r_i\ge1\) parallel orbits including offsets. Define
\[
 B_i=D[t_i^{\pm1}]^{r_i},\qquad X^v b=t_i^{h_i(v)} b,\qquad B=\bigoplus_i B_i .
\]
A finite product of matter clock operators has finite profiles of commutation exponents with the plane shifts. Thus there is an \(R\)-map \(q:F_0=R^m\to B\). Put
\[
 A=qF_0,\qquad C=B/A,\qquad \pi:B\to C.
\]
Assume each projection \(A\to B_i\) is onto. This is automatic for the usual disjoint parallel planes acting by products of shifts on spins, with a unit shift somewhere on each plane. More generally powers generating the unit ideal on each plane suffice. Individual spins need not cover all the plane orbits. For the weighted-group theorem also assume the total sums of the profiles in each orientation are equal on \(A\), precisely the stated equality of products. For instance, an individual spin charged in every direction can occupy arbitrary allowed offsets.

The gauging uses a finite list of translates generating **all** finitely supported neutral clock products, and all finite flux relations. That is the untwisted Pauli gauging of a product paramagnet, as in [Williamson](https://arxiv.org/abs/1603.05182) and [Shirley, Slagle and Chen](https://arxiv.org/abs/1806.08679). We spell out the algebra below. These hypotheses specify the scope. An aperiodic input, an action with dependent overlapping shifts within one parallel family, or a rule retaining only a proper submodule of the local couplings is not inferred from the product equality.

## 2. Why the module splitting gives physical circuits

Take a presentation
\[
 F_1 \xrightarrow{\eta} F_0 \longrightarrow A\longrightarrow0
\]
with finite free terms. Generators for the columns and for \(K=\ker\eta\) exist by Noetherianity. On the gauge qudits indexed by \(F_1\) the shift and clock stabilizer spaces are respectively \(\operatorname{im}\eta^\dagger\) and \(K\). Indeed each matter shift acts through Gauss' law as the corresponding row of gauge shifts up to sign and reflection of translations. A product of dressed clock terms has trivial matter part precisely for a column relation. Equivalently, conjugating with controlled additions of the incident matter values to the gauge coordinates removes the gauge part of each Gauss generator and leaves product-state matter. The shift terms of the original paramagnet become the stated rows. The flux terms survive because their incidence with every row is zero.

**Presentation lemma.** Any two such presentations of isomorphic \(R\)-modules give equivalent stabilizer groups after adding product qudits and applying bounded-range finite-depth circuits. The induced map on electric charges is the prescribed isomorphism, and on dual charges it is the contragredient.

Here is a constructive proof. Identify the two target modules.

1. Adding a column which is a combination of previous ones starts with a zero column. Its qudit is pinned by a single clock stabilizer. Add the combination by elementary column shears. For a basis change \(P\) taking \(\eta\) to \(\eta P\), clocks transform by \(P^{-1}\) and shifts by \(P^\dagger\). This sends the full kernel and full row module to the required ones. Each monomial shear between distinct species uses a translated matching of controlled additions with a fixed coefficient, also for composite \(n\). A polynomial shear uses finitely many such matchings.
2. Adding a generator of \(F_0\) together with a defining relation starts with an isolated identity block, hence a qudit pinned by a shift. A row shear writes the new generator as the desired old combination. Row changes do not change either stabilizer space.
3. Starting on either side, adjoin all generators on the other side, with chosen expressions in the old ones. Now both surjections from the common free module are identical. Both column lists generate its same kernel. Adjoin each other's columns by step 1 to obtain the same union. Order the species within cells by swaps. Reverse one sequence.

All expressions needed here have finite support. Given generator images, finite preimages can even be found by increasing-box enumeration. The depth may depend on the model but never on system size. The transformations lift the stated identifications on cokernels and on relations. More explicitly, a zero column adds one freely generated relation with every functional on it extendible, and an identity block adds no relations. Invertible basis changes carry functionals by precomposition. This also proves the dual assertion used in Section 4. Direct sums of presentations give independent tensor factors.

A copy of \(D[t_i^{\pm1}]\) has presentation row \((X^u-1,X^v-1)\) for a lattice basis \(u,v\) of \(\ker h_i\). The two differences form a regular sequence by a change of Laurent coordinates, so the only relations are generated by the plaquette \((1-X^v,X^u-1)^t\). These are decoupled toric layers. This use of presentation equivalence does not require a classification of codes by point sectors.

## 3. Explicit blocking

For each \(j\ne i\) pick \(v_{ij}\in\ker h_j\) with \(h_i(v_{ij})>0\). The product of \(X^{v_{ij}}-1\) over \(j\ne i\) kills every other component. By projection surjectivity, \(A\) contains on the \(i\)th component alone
\[
 \prod_{j\ne i}(t_i^{h_i(v_{ij})}-1)\,B_i .
\]
The polynomial is monic with unit constant coefficient. Each resulting one-variable quotient is finite. Hence \(C\) is finite. Choose \(N\ge1\) such that \(NT\) acts trivially on \(C\), and put \(b=N+1\).

Restrict scalars to \(R_b=D[bT]\) and identify it with \(R\) by dilation. A coarse copy of \(B_i\) has Laurent variable \(s_i=t_i^b\). Per plane orbit there is a free residue basis \(e_a=t_i^a,\ 0\le a<b\) over \(D[s_i^{\pm1}]\). Keep \(e_0\) and replace the remaining basis elements by
\[
 f_a=e_a-s_i^a e_0\quad(1\le a<N),\qquad f_N=e_N-e_0.
\]
All these columns map to zero in \(C\) since \(t_i\) acts on the \(i\)th image by a unit-height translation and \(b\equiv1\bmod N\). On the retained residues the map to \(C\) is exactly the original one with variables renamed. This follows on every plane basis vector and every monomial. Taking its kernel gives
\[
 \operatorname{Res}_b A \simeq A^{\rm coarse}
 \oplus\bigoplus_i (B_i^{\rm coarse})^{\oplus(b-1)}. \tag{1}
\]
The same statement holds with the last summand convention \(f_1=e_1-e_0\) when \(N=1\).

Restriction gives the actual blocked presentation. The adjoint in cell coordinates is the old adjoint because the projection \(\rho:R\to R_b\) onto exponents in \(bT\) makes the monomial residue basis orthonormal for \(\rho(\bar x y)\). Restriction preserves the kernel. Apply Section 2 to the actual presentation and the right side of (1). This proves the stable circuit statement, with \(r_i(b-1)\) extra stacks per orientation. The step can be repeated on the coarse copy. A purely algebraic agreement of excitation data would not on its own establish this result.
