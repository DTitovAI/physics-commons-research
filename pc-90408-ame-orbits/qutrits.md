# The isolated ternary sector, with separation in fidelity

Use the [graph conventions and tangent test](proof.md). Circulant rows below start at the diagonal and are read modulo the number of parties. Put
$$
 G_6=001110,\qquad A=0110011,\qquad B=0022220 .
$$
Here a string is a row of field elements. [Danielsen, Table 3 and the circulants in Section 7](https://arxiv.org/abs/0801.3773) gives the distance-four self-dual additive code representatives at lengths six and seven over $\mathbb F_9$, up to coordinate permutations and local symplectic maps. See also the [later classification](https://arxiv.org/abs/1106.2428). A fixed change of single-site label convention conjugates the determinant-one group to itself. Eigenvalue signs or phases on the stabilizer generators can be adjusted by a Pauli since the underlying symplectic pairing is nondegenerate.

We use this classification only to assert that there are no further **stabilizer** classes. Indeed a stabilizer AME has distance at least four by its small marginals, and a word of weight at most four exists by the dimension bound on the kernel of projection off any four sites. A decomposable state would have a pure marginal on a nonempty part of at most half the sites.

## 1. Labeled seven-party count

We count separately from the code classification. For each of $A,B$, the stabilizer labels are $(a,\Gamma a)$ as $a$ ranges over $\mathbb F_3^7$. The cut-rank test holds. For a four-set $S$, the subspace of words supported there has dimension one: $\Gamma_{S^c,S}$ has rank three. Every nonzero such word has full support $S$. At $i\in S$ write $l_i(S)$ for its projective Pauli line in $\mathbb F_3^2$.

These lines can be recovered as operator spaces from the state. The four-party reduction is proportional to the identity plus a weight-four Pauli and its adjoint, including their phases. This follows by averaging the stabilizer and tracing the complement. Subtract the scalar identity term and contract the other three sites against arbitrary matrices. At site $i$ the resulting span is exactly that of the two nontrivial Paulis on $l_i(S)$: the complementary tensors of the Pauli and its adjoint are linearly independent. Distinct lines give orthogonal spans. Consequently any LU equivalence carries the grouping of supports by lines into the corresponding grouping on the other state.

There is a stronger condition on the local map. A unitary carrying a line span to another carries its generator to a phase times a Pauli. Indeed the target line plus the identity is diagonal in a Pauli eigenbasis, and a traceless unitary with the generator's three eigenvalues in that basis is a permutation of $1,\omega,\omega^2$, $\omega=e^{2\pi i/3}$. Every permutation of three labels is affine mod 3. Two independent lines thus force a Clifford action, with determinant one on the labels by the commutator. Conversely each determinant-one map is realized by a local unitary: the images of the shift and clock give the same commutation relation, so diagonalizing the clock and cycling its eigenvectors with the shift gives the required basis. This uses the local dimension three.

The following table is obtained by solving $\Gamma_{S^c,S}a_S=0$ and taking $(a_0,(\Gamma a)_0)$ on the resulting nonzero word. Lists are the other three positions of supports containing 0. Write $Z=(0,1)$, $X=(1,0)$ and $D_\pm=(1,\pm1)$ as projective labels.

| Triples | Line for $A$ | Line for $B$ |
|---|---|---|
| 124, 356 | $D_+$ | $D_-$ |
| 136, 145, 146, 235, 236, 245 | $Z$ | $D_+$ |
| 126, 135, 156, 234, 246, 345 | $D_-$ | $X$ |
| 123, 125, 134, 256, 346, 456 | $X$ | $Z$ |

Translate this table around the cycle. At each site $i$ the unique line occurring twice singles out the unordered pair $i+R,i-R$ for $R=\{1,2,4\}$ in $\mathbb Z_7$. Orient $i\to j$ if $j-i\in R$. A permutation preserving all these unordered pairs either preserves every arrow or reverses all arrows. The local choices at the two ends of each edge must agree. A preserving permutation has at most $7\cdot3$ choices: choose the image of 0 and one out-neighbor. The out-neighbors form a directed three-cycle, and the three in-neighbors are distinguished by which one of the three out-neighbors each beats. Negation reverses all arrows. Hence there are at most 42 permutations, precisely the affine permutations since all of those preserve the unordered pairs.

All 42 lift for each graph separately. Translations preserve the graph. Multiplication by 3 generates the units mod 7. Send site $i$ to $3i$ and apply the following matrix to each column label $(x,z)^t$:
$$
 M_A=\begin{pmatrix}0&1\\2&2\end{pmatrix},\qquad
 M_B=\begin{pmatrix}0&1\\2&1\end{pmatrix}.
$$
Each determinant is one. To check the lift let $P e_i=e_{3i}$. For the corresponding graph one has $\Gamma P\Gamma=P(2I+m\Gamma)$ with $m=2,1$ respectively, by multiplying the displayed circulants. Thus every generator maps into the same stabilizer space. The phases can be reset as above.

A cross-equivalence between $A$ and $B$ would have an affine permutation. Removing it by a lift would give equivalence at fixed labels. At 0 the table would then require the projective map induced by $\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)$. Agreement on three distinct lines determines a projective map. Its determinant is $-1$ and cannot change by scalar rescaling over $\mathbb F_3$. This is impossible for a unitary. Thus the number of labeled stabilizer LU classes is
$$
 2\cdot 7!/42=240.
$$
The [program](check.py) also tests all permutations directly against the projective determinant condition, independently of the tournament count.

## 2. Full-space isolation and an explicit exclusion radius

The following small integer tests count **all** syndromes by the number of different phases in (1) of the main argument. The zero syndrome is included in the singleton count via the identity. Each test runs over the triples and the $3^6$ choices of Pauli labels on each triple, allowing zeros and coalescing repeated phases. The singletons are exactly zero and the one-site syndromes.

| Row | Missing | Singleton | Two | Three |
|---|---:|---:|---:|---:|
| $G_6$ | 0 | 49 | 120 | 560 |
| $A$ | 0 | 57 | 210 | 1920 |
| $B$ | 0 | 57 | 210 | 1920 |

In particular the linearized kernel dimensions are 49 and 57 including phase. This tests arbitrary complex state variations, with no stabilizer restriction on the perturbation. For $G_6$, [Miller, Section 11](https://www.lee-miller.com/qutrits) already gives the six labeled classes and the dimension 49 by another computation. We include the radius argument for both lengths.

Let $\phi$ be another AME, aligned by local unitaries and phase for maximum overlap $c\ge0$ with the given representative $\psi$. By compactness the maximum is attained. Write $\phi=c\psi+s v$ with $s=\sqrt{1-c^2}$, $\langle\psi,v\rangle=0$, $\|v\|=1$ if $s>0$. The maximum real overlap condition implies that $\langle v,H_j\psi\rangle$ is real for every Hermitian one-site observable. For any one-site Pauli $E$ this implies $\langle v,E\psi\rangle=\langle\psi,Ev\rangle$ by complex linear extension from Hermitian matrices.

Let $\mathcal E$ consist of all **distinct** nonidentity Pauli labels of weight at most three. We claim
$$
 \sum_{E\in\mathcal E} |\langle v,E\psi\rangle+\langle\psi,Ev\rangle|^2\ \ge\ 2 . \tag{3}
$$
One-site labels contribute four times the squared coefficient mass on the corresponding syndromes. For any remaining pair $t,-t$, select two representatives at $t$ with distinct phases. Ignoring row phases of modulus one, their two rows on $(\bar z_t,z_{-t})$ are $(1,\xi_1),(1,\xi_2)$. The smaller squared singular value is $2-|\xi_1+\xi_2|=1$. The representatives at $-t$ provide the same bound again, using different labels. Summing proves (3).

Both AMEs have zero small nonidentity expectations. Expanding those of $\phi$ and using (3) gives
$$
 2c^2s^2\le s^4\sum_{E\in\mathcal E}|\langle v,Ev\rangle|^2
 \le 26\binom N3 s^4 .
$$
For the second inequality sum over triples, possibly overcounting. On a triple the full sum of squared Pauli coefficients is 27 times the purity, and the identity contributes one. Consequently every different LU class has infidelity
$$
 1-\max_{U\ {\rm local}}|\langle\psi,U\phi\rangle|^2\ge
 \frac1{1+13\binom N3}
 =\begin{cases}
 1/261&N=6,\\
 1/456&N=7.
 \end{cases}
$$
The bound holds around every relabeling and every LU image. The infidelity is to a specified orbit, with no assumptions on the source of the other state beyond AME. We make no sharpness claim.
