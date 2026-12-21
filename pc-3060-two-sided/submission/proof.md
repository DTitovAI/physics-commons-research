# Deciding bounded-range individual eigenoperators by two-sided multiplication

Denis Titov · Independent researcher · PC-3060

## 1. Result

On a periodic chain in fixed cells let the tower, up to nonzero rung normalizations, be the coefficients of
$$
 \Psi_L(z)=\sum_{s_1\ldots s_L}\mathrm{tr}(A_{s_1}(z)\cdots A_{s_L}(z))|s_1\ldots s_L\rangle .
$$
Use $d$ polynomial letters of size $D$, homogenized to forms $A_s(x,y)$ of degree $e\ge1$ with $z=y/x$. An on-site nilpotent raising sum supplies such letters by the local exponential on the reference tensor. A supplied representation for a more general ladder must be justified. Let $R_n$ be the **constant** complex span of length-$n$ products, including $R_0=\mathbb C I$. Write $A^{[n]}$ for their physical array, keeping the order. Assume

1. products of some fixed length span the entire matrix algebra over $\mathbb C(z)$,
2. for a supplied $b\ge1$, at **each** point of the projective line some member of $R_b$ evaluates to an invertible matrix.

For algebraic inputs these certificates at specified lengths are finite tests. In 2, the coefficients of the determinant of a generic linear combination must have no common projective zero. Equivalently choose $P,Q\in R_b$ with coprime determinants. Pick a first generically invertible $P$, then avoid the finitely many proper determinant loci for $Q$ at its roots. Neither choice needs to be scalar, and the matrices need not commute. The tests include the assumptions of [#1688](https://github.com/OpenRSI-Foundation/physics-commons/issues/1688) by taking its two extreme rows for 2. No pure extreme rows, constant matrix basis or scalar marker are required here.

For fixed $r$ and $H_L=\sum_i h_i$ the translates of a Hermitian density $h$ on $r$ cells, the following are constructive real linear tests.

* Are all nonzero rungs eigenvectors for all allowed lengths, or for all sufficiently large lengths? No affine hypothesis is used.
* Does an exact decomposition into individual Hermitian eigenoperators at **some uniformly bounded range** exist? The terms may initially depend on site and length. Our bound on the necessary range is computable from local data. A variant permits complex individual eigenoperators.

The second test and the ladder in §6 are the contributions here. The first test is included to make the procedure usable together with the all-length result credited to Ren Asagiri in the [PC-3060 catalogue, entry 1265](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3060). We make no claim for unrestricted overlapping ladders without a coherent representation or for arbitrary noninjective data.

## 2. Spectral test

Here is one finite implementation. For fixed $L$ let
$$
 W_L(u,v)=H_L\Psi_L(u)\otimes\Psi_L(v)-\Psi_L(u)\otimes H_L\Psi_L(v).
$$
The equal-exponent coefficient $[u^nv^n]W_L$ vanishes precisely for dependence of the rung and its image, with a zero rung imposing no restriction. The sum $f_L$ of squared norms of these coefficients is the constant term in $u,v,t$ of the bilinear contraction of $W_L(u,v)$ with its coefficient conjugate evaluated at $t,(uvt)^{-1}$. Indeed the four exponents must agree. Polarize in the real coordinates of $h$ to get finitely many scalar sequences.

For each, before taking the constant term, summing over $L\ge r$ with weight $s^L$ gives a computable rational function. In each of the four layers keep the virtual indices and close by a trace. For a layer with $H_L$, mark exactly one window. A finite state records whether the mark is still to come, has occurred, or is partway through one of the finitely many range-$r$ input/output matrix units of the density. Windows crossing the trace seam are handled by separately fixing each possible prefix/suffix split and its matrix unit, with no other mark in that layer. Tensor the state spaces, contract common physical indices at each site, and sum the powers of the middle transition by a geometric series. Short overlaps of the fixed end pieces can be enumerated separately. This construction counts starts with multiplicities even when $L=r$.

Such a constant-term series is effectively D-finite. For example apply rational creative telescoping to the rational integrand divided by $uvt$, integrating on a product of circles about zero for small $s$. See [Bostan, Lairez and Salvy](https://specfun.inria.fr/bostan/publications/BoLaSa13.pdf). Equivalently use the D-finiteness of rational diagonals with a search for a telescoping certificate. The initial rational expression has a convergent geometric expansion on any fixed compact torus for small enough $s$. For a rational total-derivative certificate the radii can be taken generic with one monomial of each leading denominator dominant, and $s$ sufficiently small and nonzero, so each such derivative integrates to zero. The resulting differential equation yields a polynomial-coefficient recurrence by coefficient comparison.

Take a common annihilating operator for the finitely many polarizations (least common left multiple over the rational function field in $s$, then clear denominators). For the recurrence $\sum_{a=0}^q p_a(L) f_{L+a}=0$ choose $L_0$ past initial exceptions and all integer roots of its nonzero extreme coefficients $p_0,p_q$. Vanishing of the $q$ consecutive values starting at $L_0$ is equivalent to eventual vanishing, by forward and backward propagation. If $q=0$ the tail is automatically zero. Include earlier lengths for an all-length test. At the selected lengths impose the actual linear wedge equations. Squared norms only justify the cutoff. This argument also works for prescribed residue classes by stepping the transfer appropriately.

## 3. From individual summands to one boundary

At a generic parameter, all sufficiently long products span the matrix algebra. Indeed if a length spans, the letters have no common right kernel and no common left kernel. Right multiplication of the full algebra by the letters then spans it again. If a fixed-width operator $c$ has every rung as eigenvector, on a long ring its translation to a disjoint block has the same effect on the coherent vector since each rung is translation invariant. Choose the separating arcs long enough to span. With $U=c A^{[n]}$ for its width $n$ we get for all words $v,w$ and arbitrary matrices $M,N$
$$
 \mathrm{tr}(U_v M A_w N)=\mathrm{tr}(A_v M U_w N).
$$
Matrix units imply $U=c_0(z)A^{[n]}$. The rational scalar is in the finite spectrum of $c$ at generic $z$, so it is constant. The same applies for non-Hermitian summands. Thus a decomposable $H_L$ must act by one common scalar.

Center each individual term by that scalar for the term. Pad to a common width $m+1\ge r$, $m\ge1$, and average the whole decomposition over translations. There is one repeated annihilating density whose physical sum agrees with that of $h_0=h-\lambda I$ for some real $\lambda$ (total scalar divided by $L$). A density with zero physical sum on a ring of more than twice its width is $B\otimes I-I\otimes B$ for a width-$m$ operator $B$. Indeed group product-basis coefficients by their shortest support with traceless end letters. All padded placements of each nonempty word have coefficients summing to zero, so take their partial sums on one fewer site. The all-identity coefficient is zero. A Hermitian product basis preserves Hermiticity.

This proves necessity of the following equation at some finite $m$, with $Y=h_0 A^{[r]}$ and array juxtaposition using ordered products,
$$
 Y A^{[m+1-r]}=X_m A-A X_m,\qquad X_m=B A^{[m]}. \tag{1}
$$
Conversely use the repeated density $h_0\otimes I^{\otimes(m+1-r)}-B\otimes I+I\otimes B$. It annihilates each rung individually by (1), and we restore the scalar separately. Thus a solution works on every ring at least its width. Any finitely many exceptional shorter lengths can use the whole-ring operator if they pass the spectral test. Even decompositions on arbitrarily large rings at a common bound suffice for necessity. This step uses the density argument of [#1688, boundary §1](https://github.com/DTitovAI/physics-commons-research/blob/da0e4e62486e7940a142528efa02e50c59c8334b/pc-3060-tower-boundary/boundary.md).

## 4. A computable two-sided row bound

Put $\mathcal H_n=\operatorname{Mat}_D(\mathbb C[x,y]_{en})$ (homogeneous forms), $\mathcal H=\bigoplus_{n\ge0}\mathcal H_n$. Make this a graded module over $S=\mathbb C[u,v]$ with both variables of weight $b$ by
$$
 uG=PG,\qquad vG=GQ.
$$
The actions commute by associativity. The subspace $R=\bigoplus R_n$ is a submodule. We compute a number $j_0$ for which
$$
 G\in\mathcal H_j,\quad u^aG,v^aG\in R,\quad j\ge j_0
 \quad\Longrightarrow\quad G\in R_j \qquad(a\ge0). \tag{2}
$$

**Finite free ambient module.** The quotient by $u\mathcal H+v\mathcal H$ is finite dimensional. The coprime binary forms $\det P,\det Q$ of degree $d_0=ebD$ generate every homogeneous form of degree at least $2d_0-1$ by the two-variable homogeneous resultant, or by counting the kernel of the map $(f,g)\mapsto f\det P+g\det Q$ using coprimality. Multiples of the determinants lie in the required images by adjugates. In the lower grades take homogeneous lifts of a vector basis of this quotient. They generate by degree descent. Multiplication by $u$ is injective. Multiplication by $v$ modulo $u$ is injective too. Indeed if $GQ=PH$, then $P^{-1}G$ has denominator dividing $\det P$ and also equals $H Q^{-1}$ with denominator dividing $\det Q$. It is polynomial, of the correct homogeneous grade. Thus the quotient Hilbert series is $(1-t^b)^2$ times the ambient one by the two injective multiplication sequences. The free module on the lifts consequently has exactly the ambient Hilbert series, proving freeness. Coordinates in each grade are ordinary linear solves.

**Computing the row module.** Starting with $S I$, enlarge a homogeneous submodule $N\subset R$ until it is closed under all left multiplications by letters. It is essential that a letter need not commute with $P$. For each generator $W$ of $N$ and letter $A_s$ it is enough to check
$A_sP^n W$ for $0\le n<h$, where $h=D^2\operatorname{rank}_S\mathcal H$. Indeed the tuple $(E_{ab}P^n W)_{a,b}$ evolves by a fixed $S$-linear endomorphism of the free module $\mathcal H^{D^2}$, from
$E_{ab}P=\sum_c P_{bc}E_{ac}$.
Multiplication by these scalar entries is $S$-linear, as is recombining by the entries of $A_s$. Cayley–Hamilton over $S$ thus supplies the same recurrence for the required sequence. Right multiplication by $Q$ already commutes with each letter action. Adjoin any failed tests and repeat. Each strict increase occurs inside a finite free module over a Noetherian ring, so the algorithm terminates. The resulting module contains all products by left closure and is exactly $R$.

**Cutoff.** Compute a homogeneous module Gröbner basis of $R$ in the free coordinates by ordinary same-component S-pairs. Take $M$ the largest exponent of either variable in a leading monomial, including zero, and $s_*$ the greatest grade of a free basis lift. Use
$$
 j_0=s_*+2bM+1 .
$$
If a nonzero homogeneous remainder of $G$ has leading monomial $u^p v^q$ in some component, this monomial is outside the leading submodule. Both products by $u^a,v^a$ would be inside it. A divisor for the first product must have $u$-exponent above $p$, and a divisor for the second must have $v$-exponent above $q$. Thus $p,q<M$, impossible at this grade. This proves (2).
## 5. Why (2) eliminates the unknown width

Take
$$
 j=\max(1,r-1,j_0),\qquad m_*=j+D^2.
$$
It suffices to solve (1) just at $m_*$ with unknown $\lambda$ and Hermitian $B$. If $T=\sum_s\bar A_s(w)\otimes A_s(z)$ is generically invertible, or complex terms are allowed, use $m_*=j$. Here $w,z$ are independent affine parameters and the bar conjugates coefficients.

A solution at smaller width can always be right-padded. Given one at a larger width $m$, strip one letter at a time using
$$
 A X_m=(X_m-Y A^{[m-r]}) A .
$$
Over the rational function field the vertically stacked letters have full column rank, so summing the first-letter equations against suitable left matrix multipliers gives $X_m=X_{m-1}A$. The horizontal stack has full row rank, so one can cancel the last letter on substitution. Both ranks follow from generic injection. Iteration gives (1) at width $j$ without yet imposing the $B$ prescription, with $X_m=X_j A^{[m-j]}$.

Each row $G$ of $X_j$ is a rational homogeneous matrix of degree $ej$ initially. Right-pad the original $m$ if necessary so $m-j=ab$. At any projective point choose the invertible length-$b$ row $U$ of assumption 2. Since $G U^a$ is polynomial, the inverse is regular in a neighborhood of that point in a local trivialization, so $G$ has no projective pole. Explicitly a reduced homogeneous denominator with any nonconstant linear factor would have a pole at the corresponding point. Thus $G\in\mathcal H_j$.

By the row prescription at width $m$, $GQ^a\in R_m$. Slide (1) at width $j$ across $m-j$ letters. The difference $X_j A^{[m-j]}-A^{[m-j]} X_j$ is a sum of arrays with one $Y$ and only background elsewhere, so every row is in $R_m$. This also gives $P^a G\in R_m$. By (2), $G\in R_j$. Every further right-padding therefore passes the row test.

For Hermiticity additionally require
$$
 \Delta_n(X)=\sum_{|v|=n}
   \big(\bar A_v(w)\otimes X_v(z)-\bar X_v(w)\otimes A_v(z)\big)=0 .
$$
Flatten virtual indices and coefficient powers as columns. Membership of all rows in $R_n$ ensures the input columns can consistently be sent to their prescribed images. The displayed identity is Hermiticity on their span. Extend by the adjoint reverse block and zero complementary diagonal block. Under right padding $\Delta_{n+1}=\Delta_n T$. The kernels of row multiplication by powers of the $D^2$-square matrix $T$ stabilize by exponent $D^2$ over the rational function field. Since the defect vanishes at the original width, it vanishes by $m_*$. This proves necessity at the claimed finite width. Sufficiency was explicit in §3. All remaining equations are real linear in the given density and the unknown local operator and scalar, so elimination produces a basis, including representatives requiring cancellations.

## 6. A ladder escaping all pure-top block tests

On a three-state site use the reference letters $I,E_{12},E_{21}$ labelled $0,+,-$ and $Q^+=\sum_i |+\rangle\langle0|_i$. Its exponential gives
$$
 A_0=I,\qquad A_+=B=zI+E_{12},\qquad A_-=C=E_{21}.
$$
The reference is an eigenstate of total charge with charges $0,1,-1$, by balancing the two off-diagonal matrix units in the trace. Rung $n$ has charge $n$ and is nonzero for $0\le n\le L$ by testing any word of $n$ pluses and zeros. Total charge supplies an exact equally spaced Hamiltonian. One can also add repeated local Hermitian projectors onto the complement of the coherent column span, nonempty already when $3^r>4(r+1)$. Length two spans at $z=0$, hence generically. The noncommuting choices $P=x(I+C)$ and $Q=yI+xE_{12}$ have determinants $x^2,y^2$.

At every block size $n>0$ only $B^n$ supplies a top-degree coefficient. Its unavoidable next coefficient is $n E_{12}$, whereas all other words have next coefficient in $\langle I,C\rangle$. No linear combination can give a pure $z^n G$ for nonzero $G$. The extreme-row hypothesis of #1688 therefore fails at every blocking of this representation.

**No width increase for $r\ge2$.** In this example for $n\ge2$ the row space has the following basis (negative upper bounds give empty sets)
$$
 B^n,\ B^{n-1},\quad z^a C\ (0\le a\le n-1),\quad
 z^a E_{11},z^a E_{22}\ (0\le a\le n-2),\quad
 z^a E_{12}\ (0\le a\le n-3).
$$
To see generation, vary $p=0,\ldots,k$ in
$$
 B^p C B^{k-p}=z^k C+p z^{k-1}E_{11}+(k-p)z^{k-1}E_{22}
                  +p(k-p)z^{k-2}E_{12}
$$
for $k\le n-1$. For $k\ge2$ the second difference supplies the final direction, the first difference then separates the diagonal difference, and $B^{k-1}$ gives their sum after subtracting the upper-right term. For $k=1$ use $I$ and the two choices directly, and for $k=0$ use $C$. Pad by zeros. Conversely consecutive occurrences of $C$ with $q$ intervening pluses reduce via $CB^q C=q z^{q-1} C$ for $q\ge1$ and $C^2=0$. Thus words with at least two minuses stay in the displayed lower spans. Pure powers with fewer pluses also belong. Independence follows successively from the two highest diagonal degrees and the remaining matrix units. At $n=1$ the basis is $B,I,C$.

For a row $G$ of degree at most $n$ this says that the leading matrix is $aI$, the next is $b'I+cC+naE_{12}$, and at degree $n-2$ the upper-right entry is $(n-1)b'$ when $n\ge2$. If $G B^p$ passes at $n+p$, comparing its first three coefficients gives the same tests at $n$. Indeed $B^p=z^p I+p z^{p-1}E_{12}$, so the top is unchanged, the next loses $paE_{12}$ on stripping, and the third upper-right loses $pb'$. The first two tests suffice at $n=1$. Thus the stripped array in §5 already passes at $j=r-1\ge1$. Also $T$ has highest mixed term $wz I_4$ and is generically invertible. Every bounded-range decomposition can therefore be realized at the input range for $r\ge2$.

**An explicit lower bound on flat obstructions.** Put $j=r-1\ge1$. For $j\ge2$ take independent physical real row combinations $l_a$ giving $z^a I$ at width $j$, $0\le a\le j-2$. For $j=1$ take only the zero letter giving $I$. Let $S$ be the real matrix of these rows. For an arbitrary Hermitian matrix $K$ of that row count take $X=iS^* K S A^{[j]}$. Its defect is
$$
 \Delta_j=2i\sum_{a,b} w^a K_{ab}z^b\,I_4 .
$$
Thus $Y=XA-AX$ has zero defect by commutation with $T$ and passes the row test. Choose the Hermitian extension of its action on the width-$r$ columns as $h$. Its translates telescope on the tower. If a bounded Hermitian individual decomposition existed then §5 and the preceding sharpening give a Hermitian boundary at this same $j$. The scalar in (1) must be zero since the tower is nonzero and the sum is flat zero.

Two primitives at width $j$ differ only by $c A^{[j]}$. Indeed for the homogeneous difference $UA=AU$ slide across $j$ letters and evaluate an all-zero block. This gives $U_v=A_v U_{0^j}$, with the latter commuting with every letter and thus scalar by generic injection. For a difference of row-realizable primitives the scalar is polynomial by the zero word and constant by the all-plus degree test. Its defect is $(c-\bar c)T^j$. At $w=z=0$, $T=I_4+E_{12}\otimes E_{12}+E_{21}\otimes E_{21}$ has eigenvalues $2,0,1,1$, so no positive power is scalar. Hence the polynomial scalar-matrix defect can be removed only for $K=0$. Choosing a Hermitian matrix basis gives at least
$$
 \boxed{\max(1,r-2)^2}
$$
independent flat classes modulo arbitrary bounded-range **Hermitian** individual terms at each $r\ge2$. These examples do admit complex individual terms via their displayed boundary. No exact dimension is inferred from the lower bound.

For example at $r=2$ a representative for $K=(1)$ is
$i\sum_{t=+,-}(|0t\rangle\langle t0|-|t0\rangle\langle 0t|)$.
Since the zero letter is the identity, swapping it with the neighboring letter does not change the input word matrix. This realizes precisely the above difference with $X=i|0\rangle\langle0|A$.

## 7. Scope

The two-sided method does not give an all-tower affine law, nor does it require one. The AKLT milestone in [Han's #498](https://github.com/OpenRSI-Foundation/physics-commons/issues/498) and the homogeneous AKLT counts in [#1688](https://github.com/OpenRSI-Foundation/physics-commons/issues/1688) are prior results. The advance is a width decision for a strictly enlarged class of coherent tensor inputs, together with the explicit family in §6. For context see [Moudgalya, Bernevig and Regnault](https://arxiv.org/abs/2109.00548) and [Moudgalya and Motrunich](https://arxiv.org/abs/2209.03377). The finite algorithms are existence and construction bounds, potentially expensive at large physical range.
