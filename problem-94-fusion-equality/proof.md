# A sharp ancillary-support bound and all optimizers in the low-intensity class

[D39](https://openrsi.foundation/openrsi-physics/#D39) settles the universal optimum. The additional question here is which low-intensity configurations attain it and how a deficit follows from the restricted signal Gram matrices. See [scope and prior work](sources.md).

**Partial result for [OpenPhysics-Bench 94](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-fusion-1photon).** Consider one fixed passive optical isometry $[A\ B\ c]$, with two signal columns in each of $A,B$, a single ancillary column $c$ and any finite number of output rows. Write $S=\{i:c_i\ne0\}$ and $R=S^c$. Define
$$
 \alpha=A_S^*A_S,\quad \beta=B_S^*B_S,\quad r=\operatorname{tr}(\alpha+\beta).
$$

**Theorem.** The total probability of generalized Type-II success satisfies
$$
 P\le \tfrac12+\tfrac13\sqrt{\det\alpha\,\det\beta}
 \le \tfrac12+r^2/48.                                                   \tag{1}
$$
In particular $P\le 7/12$ for $r\le 2$, including every circuit with at most three outputs for the ancillary input, since $r+1\le |S|$ by the row norm bound. There is no bound on the total number of detectors, and the intensity criterion allows arbitrarily many outputs in $S$ as well. In this intensity class equality is attained exactly by the networks of Section 3, up to row phases and permutations, splitting outputs into proportional rows, unused modes and independent input-qubit bases. Equation (1) alone does not settle the unrestricted problem.

## 1. Detector minors

For an ordered list of three rows write their indices as $i_1,i_2,i_3$, with repetitions allowed. The raw two-by-two matrix $M$ has entries equal to the three-photon permanents with one chosen column from each signal pair and column $c$. The success criterion is $MM^*=\lambda I$ with $\lambda>0$. For such a record $\|M\|_F^2=2|\det M|$. The unordered physical probability uses $\|M\|_F^2/(4\prod_j m_j!)$ with output multiplicities $m_j$. There are $6/\prod_j m_j!$ orderings. Thus
$$
 P\le D:=\frac1{12}\sum_{\rm ordered}|\det M|.                           \tag{2}
$$
Equality requires every nonzero determinant to give success.

For $a,b,d$ cyclic in $1,2,3$ put $u_a=c_{i_a}\det(A_{i_b},A_{i_d})$, using the rows of $A$. Define $v$ the same way with $B$. With $\mathbf 1$ the all-ones column,
$$
 \det M=u^{\mathsf T}(\mathbf1\mathbf1^{\mathsf T}-2I)v.                 \tag{3}
$$
Indeed $M=A_{\rm rows}^{\mathsf T}K B_{\rm rows}$ with $K_{ab}=c_{i_d}$ for distinct positions $a,b$ and remaining $d$, and zero diagonal. Its cofactor matrix has diagonal $-c_{i_a}^2$ and off-diagonal $c_{i_a}c_{i_b}$. Expanding in signed minors yields (3), also when row indices coincide.

## 2. Sector bounds

Group triples by the number $s$ of positions in $S$. The $s=0$ sector vanishes. Only the $s$ active coordinates of (3) matter. For their matrix $H_s=\mathbf1\mathbf1^{\mathsf T}-2I$ the absolute values in spectral calculus are
$$
 |H_1|=1,\qquad |H_2|=2I-\mathbf1\mathbf1^{\mathsf T},\qquad
 |H_3|=2I-\mathbf1\mathbf1^{\mathsf T}/3.
$$
The diagonal constants are $d_s=1,1,5/3$, respectively. Diagonalizing over the reals and using Cauchy–Schwarz gives
$$
 |u^{\mathsf T}H_sv|\le (u^*|H_s|u)^{1/2}(v^*|H_s|v)^{1/2}.
$$
All cross terms of either quadratic form sum to zero within each sector. For example, fixing the third index and summing over the two active indices, the cross term $\overline u_1u_2$ factors through $\sum_{i\in S}\bar c_i A_i=0$. The summations are independent precisely because repeated rows have been retained.

Let $a_s$ be the squared two-row minors of $A$ summed over unordered distinct pairs containing $s-1$ indices of $S$. By Cauchy–Binet,
$$
 a_1=\det(I-\alpha),\quad a_3=\det\alpha,\quad a_2=1-a_1-a_3.
$$
Use $b_s$ for $B$. Summing $\|u\|^2$ over the sector gives $6a_s$ by choosing the ancillary position in three ways, summing its intensity to one, and ordering the signal pair in two ways. Thus a second Cauchy–Schwarz inequality over records yields
$$
 D\le\tfrac12\sum_{s=1}^3 d_s\sqrt{a_s b_s}
 \le \tfrac12+\tfrac13\sqrt{a_3 b_3}.
$$
Taking the arithmetic mean of the four eigenvalues of the two Gram matrices proves (1).

## 3. Equality classification for $r\le2$

After the equivalences in the theorem, all maximizers have the form
$$
 \begin{pmatrix}
 F/\sqrt2& F/\sqrt2 & \mathbf1/\sqrt3\\
 V/\sqrt2&-V/\sqrt2 & 0
 \end{pmatrix},
 \qquad F^*F=I_2,\quad F^*\mathbf1=0,\quad V\in U(2),                  \tag{4}
$$
with three rows in $F$. Splitting a row means replacing it by proportional copies whose squared multipliers sum to one. This preserves the exact success probability by multilinearity and the multinomial formula for count probabilities. It also preserves (2).

**Necessity.** Equality forces $r=2$ and $\alpha=\beta=I/2$ by the four-eigenvalue inequality. Take $c_i>0$ on $S$ by row phases. In sector three the two quadratic forms above have identical totals and are positive definite in their respective vectors. Equality forces them to agree pointwise, by equality in the record sum. For repeated rows $i,i,k$ in $S$, the vectors are multiples of $(1,-1,0)$ with multipliers $c_i\det(A_i,A_k)$ and $c_i\det(B_i,B_k)$. Hence the absolute two-row minors agree for every such pair. Summing their squares over $k\in S$ gives
$$
 \|A_i\|^2/2=\|B_i\|^2/2.
$$
There is no pure ancillary row. If one existed, take a triple with it and two rows with nonzero minor. Both vectors would be supported only on the ancillary position. The left side of the first Cauchy inequality would have factor 1 and the right side $5/3$, strictly larger.

Write $x_i=\|A_i\|=\|B_i\|>0$ on $S$. Parallelism classes of these rows agree for the two matrices by equality of the minors in magnitude. For nonparallel $i,k$, (3) on $i,i,k$ has nonzero determinant, hence this record succeeds. Change local bases to make both rows at $i$ equal to $(x_i,0)$. The matrix is
$$
 M=2[c_k A_i^{\mathsf T}B_i+c_i(A_i^{\mathsf T}B_k+A_k^{\mathsf T}B_i)].
$$
Its lower-right entry is zero, so its upper-left entry must vanish too. In invariant notation
$$
 A_k A_i^*+B_k B_i^*=-x_i^2 c_k/c_i.
$$
Reversing $i,k$ shows $x_i/c_i=x_k/c_k$ across classes, hence everywhere because rank is two. Both sums of squares are one, so $x_i=c_i$.

Put $a_i=A_i/c_i,\ b_i=B_i/c_i$ in this paragraph. For different classes the two unit-row inner products have equal modulus by the minor identity, and sum to $-1$. Each therefore has real part $-1/2$. Choosing one $a_i$ in each of $m$ classes gives squared norm $m-m(m-1)/2$ for their sum, hence $m\le3$. Two classes would be orthogonal by $A_S^*A_S=I/2$ (a square matrix with proportional-to-identity column Gram has the same row Gram), impossible. For three classes the sum is zero for any representatives. Changing one representative proves the normalized rows coincide within each class, also for $b_i$. Merge these proportional detector rows. The three-row matrix $[\sqrt2 A_S\ c_S]$ is now unitary, so its row norms force $c_i^2=1/3$.

The two signal frames on $S$ span $c_S^\perp$ in three dimensions. A local basis change thus makes $B_S=A_S$. Since $A^*B=0$ and both complementary Grams are $I/2$, the squared norm of $A_R+B_R$ vanishes. For one active position and two rows $i,j\in R$, the permanent matrix is proportional to the symmetrized product of $A_i,A_j$. Nonparallel rows give nonzero determinant and must be orthogonal: in a basis with $A_i=(x,0)$, success forces the upper-left entry to vanish. Hence the nonzero complementary rows form two orthogonal classes. Merging them gives precisely (4).

**Sufficiency.** Take the two nonconstant columns of the three-mode Fourier matrix for $F$, using row phases to make the ancillary column constant. All possible $F$ differ only by a right unitary, absorbable simultaneously into both input bases, changing the unconstrained $V$. For three active slots the probability is independent of $V$. For two active slots the matrix is antisymmetric, hence succeeds whenever nonzero. The total mass in this sector is independent of the choice of basis on $R$ by unitarity. For one active slot the successful outcomes use the two distinct orthogonal complementary rows. Their total mass is likewise constant. The [independent exact enumeration](check.py) at a Fourier choice and a real Hadamard complement gives respectively $5/24,1/4,1/8$, summing to $7/12$. Equivalently one may rotate the two complementary rows together in the last sector, an input basis change for that sector alone.

## 4. A bound when small ancillary tails are present

For any nonempty set $T$ of rows carrying ancillary intensity $1-\epsilon>0$, define $r_T=\operatorname{tr}(A_T^*A_T+B_T^*B_T)$. Then
$$
 P\le\tfrac12+r_T^2/48+\sqrt{10}\,\arcsin\sqrt\epsilon .
$$
The extra term vanishes at exact support. To prove this use a one-particle plane rotation taking $c$ to its normalized projection onto $T$, through angle $\theta=\arcsin\sqrt\epsilon$. The case $\epsilon=0$ is immediate. In the rotating plane the other unit direction $d$ perpendicular to $c$ rotates entirely into $T^c$, so the restricted signal intensity can only decrease. Apply (1) to the rotated determinant functional.

For detail, stack the four normalized output amplitude columns into a single vector $Z$ (unordered records with the square-root factorial normalization). Its norm is two. For $D=\frac12\sum_h|\det Z_h|$ the quadratic determinant identity gives
$$
 |D(Z)-D(Z')|\le \tfrac14\|Z-Z'\|\|Z+Z'\|\le\|Z-Z'\|.
$$
On the original three-photon states the rotation generator is $a_d^\dagger a_c-a_c^\dagger a_d$ up to sign. With exactly one photon in $c$, its two terms have orthogonal output occupations there. Their squared norms sum to $1+3\langle n_d\rangle$ by the ladder identities. Over the four normalized inputs the expectations of $n_d$ sum to $2(\|A^*d\|^2+\|B^*d\|^2)\le2$. Thus the stacked vector moves at constant speed at most $\sqrt{10}$ per radian. This estimate uses continuity of $D$. No continuity of the exact qualifying set is assumed.

## 5. Obstruction to the unrestricted determinant method

Use the normalized five-mode Fourier matrix with columns of frequencies $1,-1,2,-2,0$. In the unnormalized fifth-root ring, squared determinant magnitudes for one, two and three distinct row indices are respectively $0,80,45$, with $5,20,10$ unordered triples. The determinant scales by $5^{-3}$ on normalization. Therefore
$$
 D=\frac{(20/4)\sqrt{80}+(10/2)\sqrt{45}}{125}
   =\frac{7\sqrt5}{25}>\frac7{12},\qquad P=0.
$$
The [check](check.py) multiplies in the cyclotomic rings, enumerates all triples, tests the exact Gram predicate and verifies (3) and total probability. See [results](checks.txt). This obstruction concerns the relaxation, not the proposed physical bound. Qualifying information, or another inequality controlling lost mass, is essential even in five modes.

## 6. Comparison and checks

The boosted target probability and the circuit context are in [Bartolucci et al., Sec. VII C](https://arxiv.org/abs/2106.13825). See also [Schmidt and van Loock](https://arxiv.org/abs/2410.20261) and [Rimock et al.](https://arxiv.org/abs/2406.15666) for related fusion analyses. Our claim concerns upper bounds and equality conditions. We make no record claim. The circuit was constructed directly using two signal splitters and Fourier matrices of sizes three and two, with cyclic column phases on the three output rows. See [generator](build.py) and [exact circuit](submission/circuit.json). The [OpenPhysics-Bench program](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-lo-fusion-1photon) locally returned $7/12$. It verified the circuit only. The proof is mathematical and awaits independent review.
