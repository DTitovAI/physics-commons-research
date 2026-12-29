# Arbitrary two-edge blocks of two qutrits

Partial result for [Problem 70](https://openrsi.foundation/openrsi-physics/#task-frontier-appt-separability), 23 December 2026. This companion theorem has a separate proof and separate spectral tests. The first theorem is in [proof.md](proof.md).

## 1. Statement

Use indices modulo three. On each of the three spaces
$$
 V_r=\operatorname{span}\{|i,i+r\rangle:0\le i\le 2\},
$$
let a Hermitian block have constant diagonal $d_r$ and at most two nonzero off-diagonal conjugate pairs, of magnitudes $u_r,v_r$ (zeros allowed). Let $R$ be their direct sum, with no inter-block terms. These are a subclass of [circulant states in the sense of Chruściński and Kossakowski](https://arxiv.org/abs/0705.3534). The centre of the two edges, their complex phases, magnitudes and the three diagonal values are independent choices, subject to the spectral conditions below.

Write $t_r=\sqrt{u_r^2+v_r^2}$. Subtracting $d_r I$ and expanding the determinant gives the characteristic polynomial $x(x^2-t_r^2)$ because the third edge vanishes. Thus the nine eigenvalues in decreasing order, denoted by $p$, are the sorted union of $(d_r+t_r,d_r,d_r-t_r)$. Set $\tau=\operatorname{tr}R=3\sum_r d_r$.

**Theorem.** Suppose $p_9\ge0$ and
$$
 (-3,0,0,0,0,0,1,3,9)\cdot p\ge0,\qquad
 (-6,-3,-2,1,2,3,4,6,9)\cdot p\ge0. \tag{1}
$$
Then $R-(\tau/300)I_9$ is separable in the unnormalized cone. In particular this holds for every absolutely PPT (APPT) state in this family. For every Hermitian $E$ with $\|E\|_F\le\tau/300$, the operator $R+E$ is separable as well. Perturbations may couple different blocks. Trace is preserved if $\operatorname{tr}E=0$.

To see necessity of (1) for APPT, partially transpose pure projectors with unnormalized Schmidt amplitudes $(3,1,0)$ and $(3,2,1)$. For amplitudes $a,b,c$ the eigenvalues are $a^2,b^2,c^2,\pm ab,\pm ac,\pm bc$. In increasing order they give the two rows in (1). A global unitary can align the eigenbasis of $R$ in the opposite order, and APPT implies nonnegative trace against the test. This is the necessity argument behind [Hildebrand's criterion](https://arxiv.org/abs/quant-ph/0502170). The two rows suffice here for separability in the indicated orientation. The perturbation assertion follows by adding the separable operator $(\tau/300)I_9+E$ using the [Gurvits–Barnum ball](https://arxiv.org/abs/quant-ph/0204159). We may assume $\tau>0$, since the zero case is immediate.

## 2. A sufficient diagonal budget

The comparison-matrix approach in [Johnston and MacLean, Theorem 5](https://arxiv.org/abs/1807.06897) is relevant prior work for pairwise complete positivity. Here the comparison matrix uses all nine cells, accounting for the original edges in each of three coupled blocks and their crossed edges at once. The spectral estimate in Section 3 is the step that makes this joint allocation feasible.

Index the nine cells by the original product coordinates. Put $D=\operatorname{diag}R$, regarded as a diagonal matrix. For each nonzero $z=R_{AB}$ between $A=(i,k)$ and $B=(j,l)$ in one block, let $C=(i,l), D'=(j,k)$ be the crossed cells. Count one representative per conjugate pair. Add $w=|z|$ to both symmetric positions of each of the two edges $AB$ and $CD'$ in an initially zero matrix $G$. Put
$$
 K=D-G-(\tau/300)I.
$$
We prove $K\succ0$ in Section 3. Here is why that suffices.

There exists a vector $y>0$ with $Ky>0$. Indeed with $L=D-(\tau/300)I$, the matrix $H=L^{-1/2}G L^{-1/2}$ is entrywise nonnegative and $I-H\succ0$. Its spectral radius is less than one by $|x^*Hx|\le |x|^T H |x|$. Thus $K^{-1}=L^{-1/2}\sum_{m\ge0}H^m L^{-1/2}$ is nonnegative with positive diagonal. Take $y=K^{-1}\mathbf1$.

For the pair above use the amplitude array on rows $i,j$ and columns $k,l$
$$
 \begin{pmatrix}a&b\\ c&h\end{pmatrix},\qquad
 a=\sqrt{w y_B/y_A},\quad b=\sqrt{w y_{D'}/y_C},\quad
 h=\overline z/a,\quad c=ah/b .
$$
It has rank one, hence represents a product vector. Its projector has $AB$ entry $z$. Average the projector over the three local unitaries $Z^j\otimes Z^{-j}$, with $Z=\operatorname{diag}(1,\omega,\omega^2)$ and $\omega=e^{2\pi i/3}$. The two crossed cells belong to the other two offsets, one in each. The only off-diagonal entries that survive are $z$ and $\overline z$. At the four cells $A,B,C,D'$ the diagonal costs are
$$
 w y_B/y_A,\quad w y_A/y_B,\quad w y_{D'}/y_C,\quad w y_C/y_{D'}.
$$
Total cost at cell $v$ is $(Gy)_v/y_v$. Since $Ky>0$, the remaining diagonal after reserving $(\tau/300)I$ is positive and can be filled with product basis projectors. Each coherence may therefore have its own phase.

## 3. Finite certificate for all block data

**Coordinates.** The change $(i,j)\mapsto(r,s)=(j-i,i+j)$ is invertible modulo three, with $(i,j)=(r-s,2r-s)$. In the new grid write $a_{rs}$ for the magnitude of the edge in row $r$ *omitting* column $s$. Its endpoints are $(r,s+1),(r,s+2)$. The crossed cells in the original coordinates become $(r+1,s),(r+2,s)$ by substitution. Thus each $a_{rs}$ adds a row edge and a column edge. Each row of $a$ has at most two nonzero entries, of Euclidean norm $t_r$. Independent permutations of the rows and columns of this **comparison grid** merely conjugate $K$ by permutation matrices. No physical equivalence of arbitrary basis permutations is assumed.

**Angles.** For $t_r>0$, write the two possibly nonzero entries as $t_r(x,y)$. The nonnegative unit arc lies in
$$
 0\le x,y\le1,\quad 12x+5y,\ 5x+12y\le13,\quad x+y\le17/12
$$
by Cauchy–Schwarz. The upper boundary from $(1,0)$ to $(0,1)$ has four maximal vertices, the following two and their transposes,
$$
 (1,1/5),\quad (71/84,4/7).
$$
Indeed the first is the intersection with $x=1$ and the second is where $12x+5y=13$ meets $x+y=17/12$. The remaining vertices are dominated coordinatewise. Hence every pair is dominated by a convex combination of maximal vertices. The zero row is automatic. At fixed block data, $K$ is affine in these entries, so it suffices to check all triples of choices. Decreasing any weights preserves positive definiteness, since the quadratic form with the smaller weights on $x$ is at least that with the larger weights on $|x|$.

Each row choice, in units $1/420$, is a permutation of $(0,420,84)$ or $(0,355,240)$. A common permutation of columns fixes the first row to either of these two, leaving $2\cdot12^2=288$ tests per spectral ray.

**Spectral cones.** With an angular choice fixed, $K$ is linear in the six real coordinates $(d_0,t_0,d_1,t_1,d_2,t_2)$. Merge the three ordered triples into a single order. Up to block permutations there are $9!/(3!^3\,3!)=280$ possibilities, including a choice of ordering at ties. In each order the eight successive differences, $p_9$, and the two rows in (1) are eleven homogeneous linear forms required to be nonnegative. They imply $d_r\ge t_r\ge0$ because each triple occurs in order. The cone is pointed and its trace-one section is compact. At any vertex the active homogeneous forms have rank five. Indeed rank six would force zero, and smaller rank would admit a nonzero two-sided displacement of trace zero preserving all active equalities. This argument covers lower-dimensional cones as well.

The standard-library [exact certificate](certify.py) enumerates every five-row subset in each order, computes the one-dimensional kernel when the rows are independent, orients it by positive trace and retains it precisely when all inequalities hold. The kernel routine uses integer row operations and back substitution with common rescaling. Reduce by the gcd and sort the three $(d,t)$ pairs, since all angular choices are tested modulo the same grid symmetries. Ties may yield duplicate rays. The $280\binom{11}5=129360$ tests give 134 distinct representatives. Positive definiteness on these rays implies it everywhere on the nonzero cones by convexity and homogeneity.

**Integer matrices.** Multiply $K$ by 42000. In grid row $r$ each diagonal is $42000d_r-420\sum_i d_i$. Each entry $b$ in the angular list subtracts $100t_r b$ on the corresponding row and column edges, symmetrically. The certificate checks positivity of all nine leading principal minors of each matrix by fraction-free elimination. The pivot is the current leading minor, as follows from the bordered-minor identity. The script checks that all divisions are exact. All $134\cdot288=38592$ matrices pass, as recorded in [exact.out](certify.out). This completes the finite, computer-assisted part of the proof. Replacing the angular polygon by the coarser one tested at the end of the script fails at the indicated reserve, an internal control on the check.

The separate [second calculation](independent.py) starts with the six rays of the product cone $d_i\ge t_i\ge0$, clips by one ordering inequality at a time and then by (1). An adjacent pair on opposite sides supplies an intersection ray, with adjacency tested by the absence of a third ray on their common minimal face. It enumerates all 1680 labelled orderings. The same 134 representatives result. Rebuilding edges directly in product coordinates, it checks all $134\cdot12^3=231552$ matrices without fixing the first row orientation. A floating-point solve only proposes a positive integer vector. Positivity of this vector and its matrix image are checked by integer operations with explicit overflow bounds. This implies strict positive definiteness by symmetric diagonal scaling and strict diagonal dominance. See [independent.out](independent.out). Both checks are local.

## 4. A state beyond the first theorem

Write $R$ temporarily in units with trace 81. In every block take $d_r=9$, with
$$
 R_{(0,r),(1,1+r)}=12/5,\qquad
 R_{(0,r),(2,2+r)}=(16/5)\omega^r.
$$
Use their conjugates, with all other off-diagonal entries zero. The three triples are $(13,9,5)$. The leading principal minors of the two matrices in [Hildebrand, Eq. (5)](https://arxiv.org/abs/quant-ph/0502170) are $(10,36,72)$ and $(10,116,264)$. Thus the state is APPT. Also $8\sum p_i^2-81^2=39>0$, so after normalization its purity exceeds $1/8$.

Put $\rho=R/81$. Its middle eigenspace has zero support on the first factor's row $i=0$, by the two outer equations of each path. Every maximally entangled unit vector has squared mass $1/3$ there. In particular, $\rho$ has no maximally entangled eigenbasis. Even the perturbation bound in [the phase theorem](proof.md) cannot cover it. If a trace-one centre $C$ with a maximally entangled eigenbasis were within $\delta=17/(342\cdot9)$ in Frobenius norm, it would have an eigenvalue $\lambda$ within $\delta$ of $9/81$ by Weyl's eigenvalue inequality. Take a maximally entangled eigenvector $v$ there. Its squared mass outside the middle eigenspace of $\rho$ is at least $1/3$. Hence
$$
 \delta\ \ge\ \|(\rho-C)v\|\ \ge\ (4/81-\delta)/\sqrt3\ >\ \delta .
$$
Every radius from the first theorem is at most $\delta$.

This example also lies outside the local-unitary transforms of the conjugate diagonal-unitary invariant class of [#428](https://github.com/OpenRSI-Foundation/physics-commons/issues/428). In either outer eigenspace, the three row vectors of coefficients, written as columns, are $c,\ \pm(3/5)Xc,\ \pm(4/5)X^2Z^{-1}c$ with $X|r\rangle=|r+1\rangle$. A product eigenvector would require a common eigenvector of $X$ and $X^2Z^{-1}$, impossible since their products in opposite orders differ by $\omega$. All product eigenvectors therefore lie in the three-dimensional middle space. The symmetry in #428 would force six orthogonal product eigenvectors. The spectrum also differs from the noisy rank-four projector spectrum, and $5/81<1/(10+\sqrt{17})$, below the minimum eigenvalue in the fixed-threshold contraction construction of [#788](https://github.com/OpenRSI-Foundation/physics-commons/issues/788).

## 5. What the proof cannot do

* **Restoring a third edge.** Put diagonal 7 and all off-diagonals $-2$ in every cyclic block. The spectrum is $(9,9,3)$ repeated three times. Both Hildebrand matrices are positive semidefinite, as verified by all principal minors in [examples.py](examples.py). This is covered by the phase theorem with the ordinary Fourier columns. Each comparison vertex has four incident weights of 2, so $(D-G)\mathbf1=-\mathbf1$. Thus the two proofs have complementary uses.
* **Changing the supports.** Number the product cells $3i+j$. Place the constant diagonals $38,66,56$ respectively on $(0,1,5),(6,7,8),(2,3,4)$. Set the three real symmetric edge weights on $(0,1),(0,5),(2,4)$ to $20,21,18$. The path norms are $29,0,18$. The spectrum in decreasing order is $(74,67,66,66,66,56,38,38,9)$. The two Hildebrand leading-minor triples are $(18,72,308)$ and $(18,720,848)$, hence this too is APPT. Even allowing a same-row edge to use only its own two cells, the comparison on cells $(0,1,5)$ has diagonal sum 114 and off-diagonal sum $-2(20+21+18)=-118$, since the edge $(2,4)$ crosses to $(1,5)$. The indicator of these three cells gives a negative quadratic form. Equivalently, paying for the edges separately would require at least 118 diagonal units there by the arithmetic-geometric mean inequality. Yet the state is separable. The first two rows form a PPT local compression of size $2\times3$, separable by [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038), and the last row is diagonal and decoupled.
* **Unrestricted orientations.** Every normalized centre in the two theorems has both reductions $I_3/3$. Even the convex hull of their stated neighbourhoods has first reduction within $\sqrt3\,\delta$ of $I_3/3$ in Frobenius norm, by the partial trace norm bound and $1/300<\delta$. The spectrum of Section 4 placed in decreasing row order in the product basis has first marginal entry $39/81$, an excess of $12/81>\sqrt3\,\delta$. It is APPT and explicitly separable. Convex coverage by those neighbourhoods alone fails.

[Scope checks](examples.py) include the integer tests above and numerical reconstructions using actual product vectors for all 27 choices of centres, 270 heterogeneous trials and a zero-edge control. See [examples.out](examples.out). The statement leaves the unrestricted two-qutrit question and the full Problem 70 open.
