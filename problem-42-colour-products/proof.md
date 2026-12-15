# Sharp product counts in two six-gluon colour contraction models

Denis Titov (Independent researcher), with OpenAI Codex. Proposed partial result for mathematical review.

## 1. Two questions with fixed inputs

All statements concern tree-level pure gluon scattering in four dimensions, gauge group SU(3), coupling one, summed over physical helicities and colours without an initial-state average. Use all momenta outgoing and Parke–Taylor normalization. Treat the colour-ordered amplitudes as available at the start of the contraction. For two sets of amplitudes indexed by helicity $h$, put

$$
 B(f,g)=\sum_h {\rm Re}(f_h\overline{g_h}).
$$

The first model allows squared norms of the 60 unoriented cyclic orderings and real interferences $B(f,g)$ between orderings **with no common unordered cyclic edge**. This last constraint keeps every correction term free of a shared adjacent collinear channel. This particular interference family occurs in [Currie et al., Sec. 3](https://arxiv.org/pdf/1310.3993). We allow all 150 coefficients to be arbitrary real constants, even if they break permutation symmetry. We require equality as functions on physical phase space after the helicity sum.

**Result A.** All 60 diagonal coefficients are forced. Of the 90 possible interferences exactly 30 are necessary and sufficient in a sparsest representation. There are exactly six such coefficient vectors. Each pairs all 60 amplitudes once. This reduces the distinct interference count by a factor of three relative to using all 90 pairs. A sum of real weighted squares of real linear combinations supported on a single ordering or one admissible pair needs exactly 60 squares.

In the second model one product is $B(\sum u_i f_i,\sum v_i f_i)$ for arbitrary constant real vectors $u,v$. The input amplitudes here are the 24 orderings with two fixed end legs. Scalar weights can be included in either vector.

**Result B.** The full contraction needs exactly 24 products in the second model. The finite-colour correction relative to the conventional diagonal planar sum needs exactly 14. Rational coefficients suffice in both cases. The key is that no constant symmetric quadratic form disappears upon summing all the physical helicities.

These are counts of channels or linear-form products. A channel still includes a helicity sum, a complex product and its real part. Scalar operations forming the linear combinations have not been counted. A momentum-dependent change of variables, a fused algorithm that never forms partial amplitudes, or a program using divisions can fall outside these models. No unrestricted straight-line optimum or improved overall benchmark score is claimed.

## 2. Colour matrices and the six formulas

Use the labels $0,\ldots,5$. Let $A$ be the column of amplitudes for $(0,\sigma,5)$ in lexicographic order on permutations of $(1,2,3,4)$. Start each cyclic order at 0 and take the smaller of its two orientations, giving the list of 60 orders. Reversal has sign $+1$. The real integer matrix $K$ taking $A$ to this list is the Kleiss–Kuijf shuffle. For an order $(0,a,5,b)$ use coefficient $(-1)^{|b|}$ on every shuffle of $a$ and reversed $b$, and zero elsewhere. Write $k_i$ for row $i$, $F_i=k_i A$ and $L=K^T K$.

Use the Del Duca–Dixon–Maltoni colour contraction $C$ in this 24-element basis. For clarity colour.py constructs it directly. With $\mathrm{Tr}(T^a T^b)=\delta^{ab}$ expand the left-nested commutator starting at label 0, commuting successively with the four internal labels, then trace against label 5. Pair with the conjugate word, hence reverse its orientation. The singlet drops out at every external leg because it commutes, or gives a trace of a commutator. U(3) completeness therefore applies. The number of fundamental index loops is the cycle count of the first word permutation composed with the inverse second word permutation. Each loop contributes 3. This is the DDM convention with chain factors $i\sqrt2 f^{abc}$ in the usual half-trace normalization. In particular $C_{00}=10368$. See [Del Duca, Dixon and Maltoni](https://arxiv.org/abs/hep-ph/9910563).

For an admissible pair $i,j$ of cyclic orderings, exactly one unordered pair of legs is opposite in both hexagons. Write $e(i,j)$ for this pair of legs. For each fixed leg $k$ let $M_k$ be the admissible pairs whose shared opposite pair contains $k$. Then

$$
 \sum_h A_h^\dagger C A_h
 =1296\sum_i B(F_i,F_i)+1728\sum_{(i,j)\in M_k} B(F_i,F_j).
 \tag{1}
$$

The prefactor of the planar sum is $2\,3^4(3^2-1)$. Each $M_k$ is a perfect matching. The average of the six formulas has coefficient 576 on every admissible pair. Thus one can substitute one matching, with tripled coefficients, for the uniform expansion.

Here and below finite integer assertions are verified by the supplied short programs. In particular, enumerate 60 cycles, test intersection of the sets of adjacent edges, then intersect the two sets of three diameters. There are 90 qualifying pairs, six for each possible diameter label. For every $k$, verify that every cycle occurs once and that the sum of
$k_i^T k_j + k_j^T k_i$ over $M_k$ equals $2D$, where

$$
 D=(C-1296L)/1728 .
$$

This proves (1) separately for each helicity, including the three-minus helicities. The lower bounds require an additional step because in principle two different matrices could have the same summed contraction.

## 3. Injectivity after physical helicity summation

We prove that the 300 real functions $B(A_i,A_j)$ for $i\le j$ in the fixed-end basis are linearly independent over constant real coefficients. The proof uses a nonzero finite-field minor, with no probabilistic assumption on sampling.

Use the standard MHV formula and the CSW tree expansion, as in [Dixon](https://arxiv.org/abs/hep-ph/9601359) and [Cachazo, Svrcek and Witten](https://arxiv.org/abs/hep-th/0403047). Regard the two spinors $\lambda_i,\mu_i$ as independent complex vectors satisfying $\sum_i\lambda_i\mu_i^T=0$. On the physical slice $\mu_i=\epsilon_i\bar\lambda_i$ with $\epsilon_i=-1$ for the two incoming legs and $+1$ otherwise. Exchanging the spinor sets implements complex conjugation in each product up to consistent phase conventions. In particular the signs on individual legs drop out by their even little-group weights. A common phase per helicity cancels in the Hermitian product.

The complex momentum chart used here has the twelve components of the six first spinors and the eight components of the first four second spinors free. Solve linearly for the last two second spinors where $\langle45\rangle\ne0$. This chart is smooth and irreducible. Its physical real slice contains an open real patch of full real dimension 20. For example choose nonparallel incoming beams and four generic outgoing directions with momentum balance and nonparallel last pair. The four real equations of Hermitian momentum balance have independent differentials since two independent spinors suffice to vary the total Hermitian matrix arbitrarily. The fixed locus of the conjugate-linear involution at such points is totally real of maximal dimension. Equivalently, use real local coordinates and analytically continue the four balance equations. A holomorphic rational identity valid on that physical patch extends to the chart. Thus complex and finite-field evaluations can disprove a constant relation even though the evaluation points themselves need not be physical.

For reproducibility these are the rational functions evaluated by checkrank.py. Set $a_{ij}=\det(\lambda_i,\lambda_j)$, $b_{ij}=\det(\mu_i,\mu_j)$ and $T=\prod_i a_{r_i r_{i+1}}$ cyclically for an order $r$. With two negative legs $i,j$ use $a_{ij}^4/T$. With three, enumerate cyclic intervals $H$ of lengths 2, 3 and 4 containing exactly one negative leg $i$. The other two negatives are $j,k$. Put

$$
 q_m=\sum_{l\in H} a_{ml}\det(\mu_l,\eta),\qquad
 s_H=\sum_{l<m,\ l,m\in H}a_{lm} b_{lm}.
$$

If the order across the two cuts is $(\ldots,v,w,\ldots,x,y,\ldots)$ with $H$ running from $w$ through $x$, the contribution is

$$
 \frac{(q_i a_{jk})^4 a_{vw} a_{xy}}
 {T s_H q_v q_w q_x q_y}.
$$

Indeed the propagator separates two MHV vertices with the internal negative end on $H$. The four internal brackets replace the two cut brackets, with two reversed signs. Each diagram occurs once. A global convention for the sign of $s_H$ has no effect on these quadratic products. Take the same expression with spinors exchanged for its conjugate. The reference spinor in both evaluations is $(1,0)$. The two- and four-minus cases are parity partners, while the 20 three-minus cases are counted once. The other helicities vanish.

For each helicity let $v,w$ denote the two evaluations. Use columns $v_iw_j+w_i v_j$, with weight two for each two-minus contribution and one for each three-minus contribution, summed. Thus each column equals twice the desired bilinear. The modulus is the prime 1000003. Use seeds 1 through 300 in order, updating the integer state by $x\gets (1664525x+1013904223)\bmod 2^{32}$ before every draw and reducing each draw modulo the prime. First take six spinors $(1,x_i)$, then draw both coordinates of each of the first four second spinors. Solve for the remaining two. All divisions are tested by modular inversion. In column order lexicographic $i<j$ followed by the 24 diagonals, the resulting $300\times300$ determinant is

$$
 404710\pmod {1000003}.
$$

This proves a nonzero minor over the rationals by lifting the free coordinates to integers and solving the same linear equations. Every denominator is a unit modulo the prime. In particular the determinant of the lifted evaluation matrix is nonzero over the reals. The analytic extension above rules out any additional constant symmetric relation on the physical slice. This step matters in the presence of momentum-dependent amplitude relations.

## 4. Minimal support and uniqueness of the minimizers

Map a vector of 60 diagonal and 90 admissible interference coefficients to a symmetric matrix on the fixed-end basis by Section 2. The matrix of this map uses 60 rows $k_i^T k_i$ and 90 rows $k_i^T k_j+k_j^T k_i$ flattened on the upper triangle. Here the doubled convention for the latter rows is immaterial to rank. Elimination modulo 1000003 gives rank 145, a lower bound over the rationals. The six solutions (1) already furnish five independent differences. Indeed an affine combination with parameters $\theta_0,\ldots,\theta_5$, $\sum\theta_i=1$, has diagonal coefficients 1296 and interference coefficient

$$
 1728(\theta_a+\theta_b)\quad\text{at label }e=\{a,b\}.
$$

The map taking six numbers to all their pairwise sums is injective. Thus the real kernel has dimension exactly five and this is the full family of solutions, even for equalities imposed only on the helicity sum by Section 3.

Let $q$ be the number of zero parameters. There are at most
$\binom q2+\lfloor(6-q)^2/4\rfloor$ zero pairwise sums, since the remaining zero sums join positive and negative parameters. For $q=0,1,2,3,4,5$ the bounds are respectively $9,6,5,5,7,10$. Hence at least five labels survive. Equality forces a single parameter to equal one with all others zero. Every surviving label occurs six times, which proves the 30 bound and its equality cases.

For the weighted-square assertion, form a graph on the 60 orderings from the actual two-order supports of the squares, counting repeated edges and one-vertex terms as loops. A component with at least as many terms as vertices needs no further argument. Otherwise it must be a tree with no loops or repeated edges. Normalize the matrix on this component by 1296. Its diagonal is one and its off-diagonal part is $(2/3)Y$, where the real edge weight of $Y$ is $\theta_a+\theta_b$ on label $\{a,b\}$. At a vertex the three eligible labels are its three diameters, as also follows from the matching check. The weights sum to one. Any eligible edge absent from the component has weight zero.

On a tree, edge weights satisfying unit row sums are integers. Remove leaves, subtracting each forced integer from the remaining demand at its neighbor. The component matrix $I+(2/3)Y$ must therefore be invertible, since the rational number $-3/2$ cannot be an eigenvalue of an integer matrix. But fewer squares than vertices give smaller rank. This rules out such a component. The bound of 60 is attained with 30 matched pairs by using $1080|F_i+F_j|^2+216|F_i-F_j|^2$ per pair and summing over helicities.

## 5. Minimum with arbitrary constant real linear forms

A single product has symmetric matrix $(uv^T+vu^T)/2$. It has at most one positive and at most one negative direction, by writing a difference of two squares. The positive inertia of the sum cannot exceed the number of products, by intersecting the null spaces of the positive squares. Section 3 makes these lower bounds applicable to the summed physical functions.

The integer matrix $C$ is positive definite by exact square elimination, so its minimum is 24 and the elimination supplies rational weighted squares. For the correction use the following congruence decomposition of $D$. At each pair of indices $i,j$ listed below (zero-based), the current residual $H$ has zero diagonal entries at both indices and $b=H_{ij}=\pm1$. Take rows $x=H_{i,:}$ and $y=H_{j,:}$ and subtract $b(x^Ty+y^Tx)$. This extracts one product of signed subset sums with multiplier $2b$. It removes one positive and one negative direction by the Schur complement of the invertible two-by-two block.

~~~
(23,0) (6,19) (20,12) (11,14) (16,10)
(3,9)  (1,15) (4,17)  (22,2)  (7,13)
~~~

What remains is zero except on indices $5,8,18,21$, where it is $I+\mathbf1\mathbf1^T$. This is positive definite and splits into four rational weighted squares. Hence the inertia is $(14,10)$ and the construction attains the lower bound of 14. The file colour.py verifies all entries, the extraction, and recomposition. The optional flag --show prints the actual forms and one matching.

In particular the reduction from 90 to 30 preserves the chosen order-by-order adjacency restriction. Going to 14 uses the different model of arbitrary real constant linear forms. Neither step counts the work needed to prepare these inputs from the external momenta.

## 6. Separate five-point calibration program

The executable five-point control uses $s_{ij}=p_i\cdot p_j$ **without** the factor of two in this section only. Put $Q=\sum_{i<j}s_{ij}^4$, $P$ the sum of the products on the 12 unoriented Hamilton cycles, and $T$ the product of all ten entries. Then $S_5=432QP/T$. To see the factor, repeat the colour and shuffle construction for five legs with reversal sign minus. The fixed-end colour matrix equals 432 times the shuffle Gram matrix (diagonal 1728 versus 4). The MHV and conjugate contributions double this coefficient, while the use of half-invariants halves it. Complements of five-cycles in the complete graph are five-cycles, which gives the stated numerator. Signs of the two incoming spinors cancel around the cycle.

In one-based labels write $a,b,c,d,e,f$ for the entries 12, 34, 13, 24, 14, 23. Conservation gives $f=-a-b-c-d-e$. The entries to leg 5 are $-u,v,w,-l$ as in five.py. Let $X=ab,Y=cd,Z=ef,A=a+b,B=c+d$. Expanding with the zero row sums gives

$$
 Q=[2(A^2+AB+B^2)-3(X+Y+Z)]^2
 -3[(X+Y-Z)^2-4XY].
$$

Delete leg 5 and its two incident edges from each cycle, leaving a four-vertex path. In each path the two outer edges form one of the three opposite matchings. With $R=awl+buv$, $S=cvl+duw$ and $W=evw+ful$ this gives
$P=-(Y+Z)R-(X+Z)S+(X+Y)W$.
The generator stores $-f,-Z,-P,-T$ with positive sign conventions on the intermediate variables. The program is included as an independent calibration. Its cost of 92 scalar operations does not improve the best community five-point result.
