# 6. A family with equal products and more relations

Continue [Sections 1–3](proof.md) and [Sections 4–5](sectors.md). Here is an arithmetic example including a description of all the relations. Use one clock per vertex and heights
\(h_1=y,\ h_2=x,\ h_3=y-dx\)
in spatial coordinates for a positive integer \(d\). We also use \(x,y,z\) for the translation variables. Each plane shift acts with unit exponent on its vertices. All three orientation products are the all-spin shift. Every triple meets along a line after recentering.

The electric image consists of triples
\[
 (p_1(t),p_2(t),p_3(t))=(p(1,t),p(t,1),p(t^{-d},t)),\quad
 p\in D[x^{\pm1},y^{\pm1}].
\]
The omitted \(z\) variable acts trivially. Equivalently the first two totals agree at \(c\), and
\[
 p_3(t)-p_1(t)-p_2(t^{-d})+c
 \equiv0\pmod{(t-1)(t^{-d}-1)} . \tag{5}
\]
Indeed extend the first two by \(p_1(y)+p_2(x)-c\). All other extensions differ by \((x-1)(y-1)q\), and \(q(t^{-d},t)\) is arbitrary. The coefficients of the remainder in (5), together with the first total difference, generate all identities on plane exponents by finite duality. Evaluation at one includes the other total equality. The extra relations include a first moment condition and congruence-class sums mod \(d\). This argument remains valid when \(d\) and \(n\) are not coprime.

Write \(U=x-1,\ V=y-1,\ P=xy^d-1\). In the two-variable ring each of the three branch kernels is principal, generated respectively by \(U,V,P\). A product of the other factors restricts to a non-zero-divisor on each branch since it is a product of unit multiples of differences of distinct powers. Successive division gives intersection \((UVP)\), and likewise for any two branches. The charge module is \(R/(z-1,UVP)\), with a two-column gauging row given by these generators. The regular sequence gives \(\mathcal D A\simeq A\) since inversion preserves the ideal. Supports agree under this identification, as can also be seen without choosing generators for dual restrictions. The \(i\)th profile is zero precisely when the product of the other branch factors annihilates the sector, by injectivity on the remaining branch.

In either sector the singleton subgroups sum to the image of \((UV,UP,VP)\). The two-orientation subgroups sum to the image of \((U,V,P)\). At weight one the ideal simplifies to
\[
 (UV,U^2,V((1+V)^d-1)).
\]
Indeed \(P=U y^d+y^d-1\), and \(y\) is a unit. The displayed quotient is free over \(D\) on \(1,U,V,\ldots,V^d\). Localization removes nothing because \(1+U\) and \(1+V\) are already units, the latter by the unit constant term in the polynomial in \(y\). Thus
\[
 W_1=D^{2(d+2)},\qquad W_2=D^2,\qquad W_3=0 .
\]
The \(d=1\) case is related by an integral change of coordinates to the coplanar vertex example in [886](https://github.com/OpenRSI-Foundation/physics-commons/issues/886). Already \(d=1,2\) give different quotient orders with identical point/line data. A bounded-depth circuit preserves the equivalence of localized sectors modulo finite operators and maps plane transport to plane transport with a bounded thickening. A decoupled topological layer contributes only planons, so cannot change the quotient by the subgroup they generate. This is the quotient-sector principle of [Shirley, Slagle and Chen](https://arxiv.org/abs/1806.08625).

## 7. Separating generic cells even without extra relations

We give the invariant argument in detail since the raw set of planon orientations can change upon adjoining layers. Fix the common Euclidean embedding of the lattices, allowing a global invertible linear change of coordinates as well. Bounded changes of positions are immaterial. The argument does not posit equivalence under arbitrary nonlinear rearrangements.

Let \(\mathcal L\) consist of lines through zero such that a **fixed localized sector with nonzero class modulo all planons** has representatives of uniformly bounded diameter at sites arbitrarily far along the line, within bounded transverse distance. Here representatives are related by finite operators, without attaching extra planons at the endpoint. We allow a choice of the fixed sector before starting the transport.

Finite-depth circuits and their inverses preserve this test by the bounded expansion of supports, both for local equivalence and for the supported excitations. For a product with decoupled layers the test is unchanged. Indeed a localized product sector projects to a sector of the original system, keeping its localization bound, and the projection preserves equivalence by local operators. In the stabilizer description one simply keeps the syndrome of the original factors. More generally resolve layer superselection labels in a disk containing the excitation. An irreducible label in a decoupled product has an original label and layer labels: the commuting measurements in the independent factors can be made separately, and local intertwiners between product sectors yield original intertwiners by taking matrix elements on the other factors. Each localized layer label is mobile in its own plane and hence disappears on passing to the quotient. Conversely every original motion and every original planon persists with the other factors in vacuum. A mobile planon of the product projects to an original plane-mobile sector or to vacuum. Thus the original projection of a nonzero quotient label is nonzero, with all the specified localizations. This argument also works if layer labels are allowed to be noninvertible, using equivalence generated by attachment and resolution of layer anyons. Only ordinary decoupled two-dimensional topological orders with mobile point charges are meant here.

Use five normals of the form \(u(a)=(1,a,a^2)\), with parameters
\[
 T_4=\{0,1,2,3,4\},\qquad T_5=\{0,1,2,3,5\}.
\]
Every three are independent by the Vandermonde formula. For each set take plane stacks \(u(a)\cdot r\in\mathbb Z+\delta_a\). Choose shifts off all four-plane coincidences, for example distinct positive powers of a transcendental number in \((0,1)\). Cells are bounded because three independent heights are bounded in each cell. The cellulation is periodic with finitely many cells per unit cell. Place one spin in each open 3-cell, charged in each stack at index \(\lfloor u(a)\cdot r-\delta_a\rfloor\). A parallel plane of spins here is a slab of bounded thickness. This is the generic cell construction, with gauging specified by Section 2.

For explicit generators one may take a representative of each cell orbit with its five heights and use those as exponents in its charge column. To obtain a finite neutral generating set without a kernel oracle, order the cells in each finite translate box and take all neutral columns there as the box grows, or use the following terminating method. Present each \(B_i\) by the two tangential differences of Section 2, lift the charge columns to the free plane generators using unit-height translations and take syzygies of the augmented matrix consisting of those lifts and the tangential columns. Project onto matter coordinates. Over composite \(n\), lift first to integer Laurent polynomials and append \(nI\) columns, then reduce the syzygies modulo \(n\). Laurent variables can be replaced by polynomial inverse variables with their defining relations appended. Ordinary module elimination over the integers suffices. Use the same kernel procedure for flux generators. Equivalently the gauge and check modules are exactly the presentation in Section 2, independent of the finite lists.

Cross a single generic face between adjacent cells. The two columns differ just by a translated \(t_i-1\) in that orientation. These differences generate every individual zero-total profile, and one cell generates the common total. Hence \(A=A_0\) and \(W_1=D^5\) for both models.

By Section 4 any line in \(\mathcal L\) lies in at least two of the planes \(H_i=\ker_\mathbb R h_i\). A singleton support would have zero quotient class. Conversely for every pair \(i,j\), the difference of the two unit vectors in \(C^\vee\) is nonzero and lifts to a magnetic sector supported on that pair by Section 5. Its support is exactly that pair and it can translate by a nonzero integer vector in their intersection. Thus
\[
 \mathcal L=\{H_i\cap H_j:i<j\}.
\]
Each \(H_i\) contains four of these distinct lines. Any four edges on five vertices contain two with a shared vertex. The corresponding two lines span that vertex's plane. Consequently the planes containing at least four lines recover exactly the five original planes, regardless of any extra layers.

A linear equivalence would therefore identify the two sets of five projective dual points. The unique conic through either set is \(XZ=Y^2\): restriction of a quadratic to \((1,a,a^2)\) has degree at most four and vanishes at five parameters. An automorphism of this conic induces a projective linear map of its parameter (a rational map with rational inverse on the projective line has degree one). It preserves the set of cross ratios over all ordered quadruples. For
\((a-c)(b-d)/((a-d)(b-c))\)
the values in \((1,2]\) are respectively
\[
 \{9/8,4/3,3/2\},\qquad
 \{6/5,4/3,3/2,8/5,9/5\}.
\]
The finite enumeration is in `check.py`. Thus identical triple data and identical weighted quotients still need not give equivalent orders.
