# A line-gap test on the full Brillouin torus

**Denis Titov · independent researcher · PC-5462**

[Statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5462) · [Sources and reproduction](README.md) · [Direct matrix checks](models.py) · [Integral checks](blocks.py)

## Result and scope

We compute both line-to-point maps on integral generators and their joint cokernel for a family of complex crystalline symmetries. One consequence is a distinction between two kinds of order-two topological classes.

* For a two-dimensional glide with $c=-1,\ \kappa=+1$, the real-line map sends the **relative Chern number modulo two** onto the entire torsion subgroup. The imaginary-line map has the same image. Thus that torsion does not survive the intrinsic quotient.
* For a three-dimensional quarter screw $4_1$ or $4_3$, a $\mathbb Z/2$ summand **survives both maps for all four sign choices**. For $\kappa=-1$ it is the entire intrinsic group. For $\kappa=+1$ the group is $\mathbb Z^2\oplus\mathbb Z/2$. Section 2 proves survival and exact order by a four-band construction, independently of the classification argument.

The general calculation in Sections 3–6 treats one cyclic spatial generator acting by a signed permutation of circle coordinates, with an optional fixed axial circle carrying the screw or glide twist. It includes every lattice involution, up to an integral change of coordinates, with any continuous scalar projective multiplier for that involution. We take $\phi=+1$, allow both characters $c,\kappa$, and include no additional internal symmetries. The groups are stable groups of differences, retaining weak and representation data. We make no quotient by atomic bands. This is a partial answer to the unrestricted crystalline problem.

### Conventions

For a generator $g$ let $S(k)$ act from the fiber at $k$ to that at $gk$. Write $A^{[+]}=A$ and $A^{[-]}=A^\dagger$. At reference energy zero the symmetry is

$$
S(k)H(k)^{[\kappa]}S(k)^\dagger=c H(gk).
$$

A point gap means invertibility. A real line gap avoids the imaginary axis and an imaginary line gap avoids the real axis. Following [Shiozaki, §§2–3](https://arxiv.org/abs/2509.06879), flatten the point gap by polar deformation and the two line gaps to Hermitian and anti-Hermitian unitaries, respectively. Polar deformation commutes with adjoint and with multiplication by a sign. Write $L_r,L_i,P$ for the three stable groups, $f_r,f_i$ for forgetting the extra line condition and $Q=P/(\mathrm{im}\,f_r+\mathrm{im}\,f_i)$.

## 1. A detector for the glide subgroup

Take coordinates $(z,x)$ modulo $2\pi$. The glide sends $x$ to $-x$ and has square $e^{-imz}$ with $m$ odd. Here consider a **commuting** glide. A pair of flattened point Hamiltonians determines a relative unitary $U=H_1 H_0^\dagger$ with ordinary glide covariance. More generally the two maps may be between the same pair of bundles. Then $U$ is an automorphism of their common target. In the doubled model with both signs positive the reference off-diagonal unitary identifies the two bundles.

On each of $x=0,\pi$ the glide eigenvalue $+e^{-imz/2}$ on the interval $0\le z\le 2\pi$ labels a sector that ends in the opposite sector. Lift the argument of the determinant of $U$ in that sector to $a_j(z)$, $j=0,\pi$. Lift the argument of $\det U(0,x)$ to $b(x)$ on $0\le x\le\pi$. Define

$$
d_j=\frac{a_j(0)+a_j(2\pi)-b(j)}{2\pi},
\qquad \nu(U)=(d_\pi-d_0)\bmod 2 .
\tag{1}
$$

The exponentials of the two endpoint arguments multiply to the full determinant at $(0,j)$, so $d_j$ is integral. Changing a sector lift adds an even integer. Changing the lift of $b$ shifts both integers equally. Using the other square-root branch also gives the same parity. Indeed the two possible sector formulas sum, modulo two, to the winding of the full determinant in $z$, which is independent of $x$. For the latter assertion lift the full argument on each boundary starting at $b(j)$ and subtract the first sector lift to obtain the second one.

Determinants on eigenspaces need no choice of frame. On a homotopy the arguments lift on the corresponding rectangles, so the integer differences are constant. The formula is additive for products of compatible automorphisms and for direct sums, is invariant under changes of basis, and vanishes on an equal pair. Consequently it defines a homomorphism on stable differences. A Hermitian unitary $F$ with the commuting glide contracts to $iI$ through $\cos(t)F+i\sin(t)I$, $0\le t\le\pi/2$. Multiplication by $i$ gives the analogous statement for an anti-Hermitian unitary. Both line images therefore have zero detector in this symmetry class.

Put

$$
V(z)=\begin{pmatrix}0&e^{-imz}\\1&0\end{pmatrix},
\qquad A(x)=\operatorname{diag}(e^{ix},e^{-ix}).
$$

Here $VAV^\dagger=A(-x)$. The full determinant of $A$ is one and the fixed-line matrices are $I,-I$. We can take $a_0=0$, $a_\pi=\pi$, $b=0$, so $\nu(A)=1$. This is the familiar glide generator of [Gomi–Thiang, Proposition 5.6](https://arxiv.org/abs/1804.03945), up to the orientation of the axial coordinate and a periodic rephasing of the glide for odd $m$. Their other generator depends only on $z$ and has $\nu=0$. Thus (1) reproduces their torsion coordinate in this basis.

For later use, here is an equivariant two-copy contraction, of the rotation type used by Gomi–Thiang. Set $C=\operatorname{diag}(I,V)$ and let $R(t)$ be the real two-copy rotation with rows $(\cos t,-\sin t),(\sin t,\cos t)$, tensored with the band identity. Then

$$
F_t=C^\dagger (A\oplus I) R(t) (I\oplus A^\dagger) R(t)^\dagger C .
\tag{2}
$$

It starts at $A\oplus A$ and ends at $I$ at $t=\pi/2$. It is unitary and covariant for $V\oplus V$ throughout. This follows from $V^\dagger A^\dagger V=A$, and from commutation of $C$ and $R(t)$ separately with $V\oplus V$.

## 2. A screw class that survives both line images

Let $g(x,y,z)=(-y,x,z)$, $m=1$ or $3$. Use the $V$ of Section 1 and take

$$
S=\begin{pmatrix}0&V\\ I&0\end{pmatrix},\qquad
H=A(x)\oplus c A(y)^{[\kappa]},\qquad H_0=I\oplus cI .
\tag{3}
$$

All entries have finite Fourier support. We have $S^2=V\oplus V$, $S^4=e^{-imz}I$. Both matrices are unitary. Conjugation of $H^{[\kappa]}$ by $S$ gives $cA(-y)\oplus A(x)^{[\kappa]}=cH(gk)$, and $H_0$ satisfies the same symmetry.

Restrict the **symmetry** to $g^2$ and the **momenta** to $y=0$. The two signs on $g^2$ are positive. On this torus the symmetry is precisely the commuting glide of Section 1, and the relative matrix is $A(x)\oplus I$. Formula (1) gives one. Restriction commutes with passage from either line gap to a point gap. Every element of the sum of those images has detector zero, including differences of bands on other bundles. The class of (3) therefore survives in $Q$.

For the upper bound on the order, permute two stacked copies into the two screw sectors. In (3) replace $V$ by $V\oplus V$ and $A$ by $F_t$ from (2), once at $x$ and once at $y$ with the indicated adjoint and sign. The same transformation law holds at every $t$. The endpoint is two copies of $H_0$. This proves **exact order two** already in $P$ and again in $Q$. The detector and contraction do not assume the group computations below.

## 3. Forgetting one Clifford generator

Here is a uniform construction of the two maps. Use the stable doubled formulation of [Shiozaki, Definitions 3.1–3.6](https://arxiv.org/abs/2509.06879). Denote Pauli matrices on the doubling space by $X_0,Y_0,Z_0$. The flattened double $D$ has off-diagonal entries $H,H^\dagger$, anticommutes with $Z_0$, and has symmetry $U$ acting on $D$ by $c$ and on $Z_0$ by $\kappa$. In the original matrix picture $U=S\otimes X_0^q$, where $q=(1-\kappa)/2$.

Make the generator commute with $D$ by using $U'=Z_0^p U$, $p=(1-c)/2$. Its power around a cycle of length $n$ differs from the original multiplier by the constant $(-1)^{pq n(n-1)/2}$. A constant phase on $U'$ removes this factor, using the same choice for both line maps. This gauge works for a cyclic group with complex-linear sewing matrices. We do not assume it works for general projective groups.

The first Clifford generator $Z_0$ has character $\kappa$. A real-line flattening adds the anticommuting $Y_0$ and an imaginary-line flattening adds $X_0$. Their characters under $U'$ are $c\kappa$ and $c$, respectively, by Pauli conjugation. In particular the two signs on the **added** axes are not interchangeable. Let $\mathbb R_\chi$ denote a real line with character $\chi$, and set

$$
V_P=\mathbb R_\kappa,\qquad W_r=\mathbb R_{c\kappa},\qquad W_i=\mathbb R_c .
$$

Write $K(B;E)=K^0_{G,\tau,cpt}(B\times E)$ for complex equivariant K-theory with the projective multiplier $\tau$ and compact support in the representation variable. Then

$$
P=K(B;V_P),\qquad L_j=K(B;V_P\oplus W_j),\qquad
f_j(\alpha)=\left.\alpha\right|_{w_j=0}.
\tag{4}
$$

Here $B$ is the entire Brillouin torus. To spell out the identification, we use the Clifford form of equivariant suspension (the Atiyah–Singer map and the Clifford step of the Thom isomorphism in [Gomi, Theorems 3.8, 3.19 and 4.20](https://arxiv.org/abs/1705.09134)). In the complex case the generators may be taken self-adjoint with square one. A pair of gradations $D_1,D_0$ on the same twisted module, anticommuting with the Clifford action $\Gamma$ of $E$, gives the relative pair on its unit ball

$$
\sqrt{1-\|v\|^2}\,D_a+\Gamma(v),\qquad a=1,0 .
$$

These are equivariant involutions agreeing on the sphere. This is the radial Clifford suspension, equivalently iterated interval suspension with rounded corners. One uses the Clifford action of the actual representation, before any replacement by an oriented Thom class. This retains sign directions. For an explicit interval iteration use coefficients $(u,\sqrt{1-u^2}v)$ on the two Clifford generators and $\sqrt{1-u^2}\sqrt{1-v^2}$ on the gradation, with $u,v\in[-1,1]$. The coefficient map takes the square to the disk with degree one on the quotient by their boundaries and respects the two sign actions. Equivalently its straight-line homotopy to radial rescaling, normalized on the boundary, gives the same relative class. The finite group, compact torus and finite-rank twisted modules are within the finite-dimensional Karoubi formulation. Setting the last coordinate to zero gives exactly the pair with that Clifford generator forgotten. This proves both the identification and the map in (4).

For clarity about stable representatives, with two Pauli axes the doubled module factors as a multiplicity space times the Pauli module. Undoing $Z_0^p$ and the fixed phase gives sewing of the form $S\otimes X_0^q$, since the remaining operator commutes with the Pauli algebra. With only the grading $Z_0$ one may append an equal pair on the same module with reversed grading. The two copies then have grading $Z_0\otimes\operatorname{diag}(1,-1)$. Relabeling a copy by its sign times the original grading gives standard doubling, with the copy label flipped precisely for $\kappa=-1$. This does not double the difference class.

If a globally trivial underlying band bundle is desired, embed the resulting multiplicity bundle $A$ equivariantly in a finite twisted regular bundle $F$ with trivial underlying bundle. Such an embedding is obtained from an ordinary embedding by taking all translates in the twisted regular action. Write $F=A\oplus B'$. Append an equal pair on $\chi A$ using the old reference Hamiltonian with the sewing rephased by $\chi$. On $B'\oplus\chi B'$ append the equal pair given by exchanging the summands. Take $\chi=c$ for a point or real gap, and $\chi=c\kappa$ with the exchange multiplied by $i$ for an imaginary gap. The resulting space is $F\oplus\chi F$ and the added pairs have the required symmetry and gap.

A trivial added real line gives the zero map by moving its zero slice to infinity in compactly supported K-theory. For a sign line, the exact sequence of its disk and sphere identifies the image with the kernel of restriction to the subgroup on which that sign is trivial. In particular, if both added lines are sign lines of a cyclic group they give the same image. The calculation below fixes compatible generators so that the two maps in that case have identical matrices.

## 4. The orbit rule on a torus

Let $G=C_n=\langle g\rangle$ act by signed permutations on $d$ circle coordinates. Use either a point $B_0$ and trivial multiplier, or one further **fixed** circle $B_0=S^1_z$ and the projective relation $S^n=e^{-imz}I$ (the power means the ordered product along the orbit). The multiplier is pulled back from $B_0$. A constant spin phase can be absorbed into the generator. Write $B=B_0\times T^d$.

For each orbit of subsets of the $d$ coordinates choose a representative $J$, including the empty set. Let $r$ be its orbit length, $H=\langle g^r\rangle=C_h$, $h=n/r$. Let $E_J$ be the signed permutation representation on the selected real coordinate axes, restricted to $H$. For each of the three groups in (4) take the direct sum of the blocks

$$
K^0_{H,\tau|_H,cpt}\big(B_0\times(E_J\oplus V|_H)\big),
\quad V=V_P,\ V_P\oplus W_r,\ V_P\oplus W_i .
\tag{5}
$$

In (5), the subscript in $W_r$ denotes the real-line axis, independently of the orbit length. Both maps act blockwise, by setting their extra coordinate to zero. In particular the signs to use are the **restricted** characters, the $r$-th powers of the signs on $g$. The generator of $H$ has $h$-th power $e^{-imz}I$ in the axial case.

Here is a proof that needs no choice of extension of a filtered group. Use $0$ as basepoint of each circle and filter by the number of non-basepoint coordinates. The successive pointed quotients are wedges of smash products of the selected circles. Each smash product is the one-point compactification of $E_J$, using $\cot(k/2)$ on the punctured circle. The summands over an orbit are induced from its stabilizer. The relative K-group at this stage is therefore (5), summed over subsets of that size.

To see the splitting integrally, first work equivariantly for $H$. Project onto the selected coordinates, collapse their fat wedge and pull the compactly supported class back as a relative class vanishing on the previous filtration stage. Induce by summing the translates over $G/H$, with the given twist. This is ordinary induction of twisted bundles using the restricted multiplier, or equivalently pullback to the orbit cover followed by direct sum in each finite fiber. On the relative quotient it has the required class on the selected smash summand. Every other translate there factors through the collapsed wedge. There is no factor of $r$. This construction extends each relative generator to the entire product relative to the previous stage. Inductively every absolute class on each stage extends to the entire product, in both degrees. The connecting maps vanish, and these lifts split the exact sequences. Projection, collapse and induction all commute with restriction of an extra axis. This proves (5), including for an axial twist. Compare the signed-permutation splitting of [Cornfeld–Carmeli, Appendix B.4](https://arxiv.org/abs/2009.04486).

### Why this covers all lattice involutions

For an involution on a free integral lattice $M$ write $M_\pm$ for the integral eigensublattices. Then $2M\subset M_++M_-$ and a coset of $M/(M_++M_-)$ is encoded by $(v+gv,v-gv)$ modulo $(2M_+,2M_-)$. Both component projections from this quotient are injective. For example, if $v+gv=2w_+$ then $v-w_+$ is integral and anti-invariant. The image is the graph of an isomorphism between two binary subspaces. Choose integral bases of $M_\pm$ lifting adapted binary bases, possible by elementary row operations. For every paired basis element $a,b$ the vectors $(a+b)/2,(a-b)/2$ belong to $M$ and are exchanged. Along with the unused eigenvectors these generate $M$, by the coset description, and are independent. These are fixed, reversed and exchanged circles in suitable torus coordinates.

A normalized scalar multiplier for $C_2$ is determined by the invariant phase $w(k)=S(gk)S(k)$, understood as a scalar. A periodic rephasing of the generator multiplies it by $v(gk)v(k)$. The winding vector of $w$ vanishes on reversed coordinates and is equal on the two members of each exchange pair. Remove equal windings on a pair by rephasing on just one member. On fixed coordinates one can remove every even winding. After removing a character with the required original winding, the remaining invariant phase has a continuous real logarithm. Its change under the involution is a constant integral multiple of $2\pi$, necessarily zero after applying the involution twice. This part therefore has an invariant square root. Finally an integral basis change among fixed coordinates takes any nonzero binary winding to one coordinate, up to even windings. This proves the two normal forms $1$ and $e^{-iz}$.

## 5. Computing each block on generators

Use the following rules on the **target** representation $E_J\oplus V_P|_H$. Decompose it into real trivial lines, real sign lines when $h$ is even, and complex planes. Count the trivial lines modulo two as $l$ and the sign lines modulo two as $b$. Complex planes, pairs of trivial lines and pairs of sign lines are removed by complex equivariant Bott periodicity. Concretely, a signed permutation cycle of length $s$ with product of signs $\epsilon$ has characteristic polynomial $u^s-\epsilon$. Its contributions to the two counts are the multiplicities of $+1$ and $-1$. Keep a fixed Bott orientation on each removed plane. To get a source block add one trivial or sign line as prescribed in (4).

Write $R_h=\mathbb Z[t]/(t^h-1)$ for the character ring. For $h$ even put $\delta=t^{h/2}$ and $I_h=(1-\delta)R_h$. Use $M_0=R_h$ with basis $t^j$, $0\le j<h$, and $M_1=I_h$ with basis $t^j(1-\delta)$, $0\le j<h/2$. For odd $h$ only $M_0$ occurs.

**Point base.** The block is $M_b$ if $l=0$ and zero if $l=1$. Indeed for one sign line its unit sphere is $H/\ker\delta$. The restriction $R_h\to R_{h/2}$ surjects, with kernel $I_h$, giving the result by the compact-support sequence. One ordinary suspension switches parity.

A trivial added line always gives the zero map. For an added sign line the two nonzero coefficient rules, indexed by target parity $b$, are

$$
\begin{aligned}
b=0:\quad I_h&\longrightarrow R_h,&
 t^j(1-\delta)&\longmapsto t^j-t^{j+h/2},\\
b=1:\quad R_h&\longrightarrow I_h,&
 t^j&\longmapsto t^j(1-\delta).
\end{aligned}
\tag{6}
$$

The first is restriction from a sign line to its origin. For the second, include the remaining sign axis in the complex sign plane, then restrict to its origin. The complex Bott element there has Euler value $1-\delta$ by its two-term exterior algebra model. The first map is injective, giving the second formula with the stated generator convention. One can choose the order of the surviving sign axis followed by the added one in each source. This also explains why no factor of two should be inserted in either map. Compare [Gomi, Propositions 3.6–3.8](https://arxiv.org/abs/1310.8446) for $h=2$.

**Axial base.** On cutting the fixed circle, a root $e^{-imz/h}$ removes the multiplier. After one circuit the local characters are relabeled by $\mu=t^m$ or its inverse, depending on cut orientation. Choose $\mu=t^m$. Inverting it gives identical invariant and coinvariant groups. The block is

$$
l=0:\quad M_b^\mu=\ker(1-\mu),\qquad
l=1:\quad (M_b)_\mu=\operatorname{coker}(1-\mu).
\tag{7}
$$

To see this, cover the circle by two arcs meeting in two arcs. The difference map on local coefficients has components $u-v,u-\mu v$ after compatible trivializations. Its kernel and cokernel give (7) since exactly one coefficient degree can be nonzero. There is no unresolved extension. The maps are zero for an added trivial line and are induced by (6) for a sign line. In the latter case the degree $l$ is unchanged, so the same kernel or cokernel is used for both groups. For a trivial line, vanishing follows directly from the zero-slice homotopy, including between different degrees of the circle construction.

Here is the integral generator prescription. On $R_h$ the action is a permutation. On $I_h$ use the displayed basis, changing sign whenever an exponent wraps by $h/2$. For a cycle returning with positive sign, use the signed orbit sum for invariants and its initial vector for coinvariants. For a negative return use no invariant and the initial vector of order two for coinvariants. This follows by eliminating successive basis vectors with the relations $v=\mu v$. A negative return leaves the single relation $2v=0$. Formula (6) on these vectors is the entire matrix prescription. For example, the coinvariant of an initial vector is not the class of its orbit sum.

For explicit ranks put $D=\gcd(h,m)$ and $L=h/D$, including $D=h$ if $m=0$. The $R_h$ block is $\mathbb Z^D$ in both parities. For $I_h$ the possibilities are as follows.

* When $L$ is odd, multiplication by $\delta$ pairs distinct character cycles. The $I_h$ block is $\mathbb Z^{D/2}$ in each parity. On each pair (6) gives $a\mapsto(a,-a)$ towards $R_h$ and $(u,v)\mapsto u-v$ towards $I_h$.
* When $L$ is even, $\delta=\mu^{L/2}$ as a character. In each of the $D$ cycles the sign basis returns with a minus sign after $L/2$ steps. The $I_h$ block is zero for $l=0$ and $(\mathbb Z/2)^D$ for $l=1$. The map towards $R_h$ is zero. The map from $R_h$ onto the odd block reduces each coordinate modulo two.

**Taking the quotient.** If both added characters restrict trivially, keep the entire point block. Otherwise take the cokernel of the one sign rule, even when both maps use it. An $I_h$ target then disappears. An $R_h$ target over a point retains one integer per pair of characters if $l=0$ and vanishes if $l=1$. Over a circle it retains $D/2$ integers for $L$ odd, or all $D$ for $L$ even. These rules and (5) determine $Q$ and both individual maps without any spectral-sequence extension choices.

## 6. Worked cases and the Chern parity formula

### Mirrors and half turns

For $(x,y)\mapsto(-x,y)$ the four subsets contribute with their actual signs. In the $c=-1,\kappa=+1$ example only the subsets containing $y$ have nonzero point blocks. In order $\{y\},\{x,y\}$ the two maps are both the inclusion $I_2\to R_2$ followed in direct sum by $R_2\to I_2$ from (6). Thus $P=\mathbb Z^3$ and $Q=\mathbb Z$. For a half turn $(-x,-y,z)$ the same sign choice leaves one integer each from $\{z\}$ and $\{x,y,z\}$, giving $Q=\mathbb Z^2$. See [all sign choices](blocks.txt).

### Glide

For the two-dimensional glide, the empty and transverse subsets are the only ones. With $c=-1,\kappa=+1$, both source groups have a $\mathbb Z/2$ base summand and a $\mathbb Z$ transverse summand. The point-gap group in that order is $\mathbb Z\oplus\mathbb Z/2$. Both maps are

$$
(\epsilon,n)\longmapsto(0,n\bmod 2).
\tag{8}
$$

With $c=\kappa=+1$ the point-gap group is the same but both maps vanish. The two intrinsic quotients differ.

We can identify the integer in (8) without choosing a Bott sign. Take $m=1$ and, for the Hermitian antisymmetric glide, the following finite Fourier model before flattening. Use $H_0=Z_0$ here as a two-band reference and set

$$
w=\tfrac12[(1-e^{-iz})+(1+e^{-iz})\sin x],\qquad
F=\begin{pmatrix}\cos x&w\\\overline w&-\cos x\end{pmatrix}.
$$

One has $VFV^\dagger=-F(z,-x)$, $V H_0 V^\dagger=-H_0$ and $F^2=(1+\sin^2(z/2)\cos^2 x)I$. The unit vector proportional to $(\Re w,-\Im w,\cos x)$ hits the north pole only at $(0,0)$ modulo the periods. Indeed $w=e^{-iz/2}(i\sin(z/2)+\cos(z/2)\sin x)$. The transverse Jacobian with variables $(z,x)$ at the north pole has determinant $1/2$. The two-band degree formula, equivalently the pullback of the Hopf eigenline, gives absolute Chern number one. The reference is constant.

For every pair the difference of negative-bundle Chern numbers is an additive integer, zero on torsion and on the base-circle summand. Since the example gives absolute value one, this integer identifies the free summand up to sign. Thus (8) is the parity of the **relative** Chern number. For the imaginary line apply this statement after multiplying the pair by $-i$. The scalar rotation preserves the symmetry for $\kappa=+1$.

There is a direct check. The relative unitary is $F H_0/\sqrt{F^2}$, with the square root interpreted as a positive scalar. Its determinant is one. On the two fixed lines the positive-branch eigenvalue is proportional, by a positive factor, to $\cos x-i\sin(z/2)$. Its endpoint arguments can be taken as $0,0$ and $-\pi,-\pi$. Equation (1) gives odd parity. The glide in this paragraph acts by *antisymmetry* on each Hermitian Hamiltonian but by commuting covariance on their relative product, which is why Section 1 does not force a zero here.

### Quarter screw

For $g(x,y,z)=(-y,x,z)$ and $m=1,3$ the empty subset and the full planar subset have stabilizer $C_4$. The plane is a complex representation, so the two blocks agree. With $\kappa=+1$ each target is $\mathbb Z$ by the $R_4$ coinvariants. Both line images are zero there, since their added axes are trivial or give a map from torsion to a free group. For $\kappa=-1$ each target is zero by the $I_4$ invariants.

The orbit of the two singleton subsets has stabilizer $C_2$. Its chosen coordinate is reversed by $g^2$. The point axis restricts to the trivial line, so $l=b=1$ for the target. The axial multiplier has odd winding and (7) gives $\mathbb Z/2$. Both added axes restrict trivially and hence both images vanish. This proves the groups stated at the outset and locates (3) in their unique torsion subgroup. In particular the action of the proper stabilizer cannot be replaced by the generator's action on a putative one-coordinate sector.

For comparison, [Shiozaki–Sato–Gomi, Eq. (28) and §V](https://arxiv.org/abs/1802.06694) give associated graded data for the ordinary symmetry case. For space groups 76 and 78 the degree-one entry contains both order-two and order-four factors. Their sequence includes a degree-three integer, and reading that page as a direct sum would give the wrong group. Here the full-torus splitting and the axial calculation compute the group directly.
