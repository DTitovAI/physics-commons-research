# Finite tests for a whole coherent tower

Denis Titov · Independent researcher

## 1. Input and outputs

We address [PC-3060](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3060) on periodic chains measured in fixed cells. Suppose the tower is given, up to nonzero scalar factors at each rung, by the coefficients of

$$
 \Psi_L(z)=\sum_w \operatorname{tr} A_w(z)\,|w\rangle,\qquad
 A_w=A^{w_1}\cdots A^{w_L}.
$$

Here the $d$ matrices are polynomial of degree at most $e\ge1$ and size $D$. A physical row is allowed to be any **constant** complex linear combination of words, extended multilinearly on disjoint segments. Write $R_j$ for the complex linear span of all length-$j$ product matrices, as polynomials, with $R_0=\mathbb C I$. The finite certificates we require are

1. $I,z^e G\in R_1$ for an invertible constant matrix $G$.
2. For a supplied $b\ge1$, $R_b$ contains every constant matrix and $z I$.

The first condition is about two rows, not about the whole top coefficient space. An on-site nilpotent raising sum produces polynomial tensors by applying the local exponential to the reference tensors. Periodic staggering can be included in a cell. More generally a supplied coherent representation must be justified for the ladder at hand. We do not assume such a representation exists for arbitrary overlapping noncommuting raising terms. All computations can be performed over algebraic numbers for algebraic data.

Let $h=h^\dagger$ have range $r$ cells and $H_L$ be the sum over translations. Blocking a one-site invariant Hamiltonian includes all starting positions in one cell density. The output is a finite system of real linear equations for the following two spaces.

* **Eigenstate condition.** Every nonzero rung is an eigenstate on all sufficiently large rings. The energies are forced to be $L\lambda+n\omega$ with common real constants. Section 2 supplies an explicit test on just two lengths. Short lengths, if desired with no affine requirement, can be tested separately.
* **Individual eigenoperators.** Among the above sums, which can be expressed exactly on the whole Hilbert space as a sum of bounded-range Hermitian terms each having every rung as an eigenvector? Arbitrary decompositions are allowed, even nonuniform in position and ring size, with only the range required uniform. The [second test](boundary.md) eliminates the unknown range. It also works without Hermiticity of the summands. A nonzero spacing excludes both decompositions. For flat energies it is a finite boundary equation. Failure for Hermitian summands means that Hermitian local terms need cancellations. We specify the two tests to avoid ambiguity between conventions for Type II.

For the [spin-one AKLT tower](aklt.md) on pairs the second test costs **no increase of range in cells**. These results are independent of an official checker. They are restricted to the stated family.

## 2. Recovering the affine law

Use the following sufficient sizes, without any optimality claim:
$$
 P=2b+2r,\qquad k=e(P+r),\qquad N=(k+2)(b+2r).
$$

It suffices to check the eigenvector condition for $0\le n\le k$ at any two consecutive lengths $N',N'+1$ with $N'\ge N$. No relation between the tested energies has to be assumed. A zero vector would impose no equation.

To prove this, first contract the ground state on the row giving $I$ at every cell. Its amplitude is $D$. Each translated insertion has the same coefficient at degree zero. Thus the ground energy is $L\lambda$ for one constant $\lambda$. Now insert $n$ length-$b$ markers giving $z I$, leaving at least $r$ identity cells between consecutive markers, also cyclically. The unperturbed amplitude is $D z^n$. Each translated term hits at most one marker. A term missing them all contributes the same ground coefficient to degree $n$. For terms hitting one marker the other markers give $z^{n-1}$, so the relevant coefficient is the degree-one coefficient in the affected region, independent of the number and placement of the other markers. Each marker has exactly the same list of $b+r-1$ affected translates. The energy is therefore $L\lambda+n\omega$ with one common $\omega$ for both lengths. This proves nonvanishing of all tested rungs. The constants are real since the Hamiltonian is Hermitian. (The test can directly use the common affine form.)

Define the insertion tensor on $r$ cells
$$
 Y=h A^{[r]}-\lambda A^{[r]}
 -\omega(z\,\partial_z A) A^{[r-1]} .
$$
Here $A^{[j]}$ denotes the array of length-$j$ products, juxtaposition contracts successive virtual indices, and $h$ acts on the physical indices. A cyclic sum of insertions of $Y$ is precisely the residual $(H_L-L\lambda-\omega z\partial_z)\Psi_L(z)$. For any product row denote its contracted residual by $C(w)$. All coefficients through $k$ vanish on the two tested rings.

## 3. Removing long stretches of identity

Take an arbitrary word of length $2r\le l\le P$ and choose two cuts with at least $r$ original cells on each arc. At either cut, or both, insert identity rows in a run of at least $r$ cells per used cut.

For fixed used cuts the residual on this padded word has degree at most $e(l+r)$. Only an insertion can make padding contribute degree, and it has at most $r$ legs. The residual is affine in the individual padding lengths. Indeed the terms near the two ends of each run have fixed contexts, all other padding contracts to identity, and a run of length $m$ contributes $m-r+1$ internal copies of the same trace with $Y$ acting on identity rows. Its value may depend on the cut through the order of the original matrices. To account for this, first consider the single-run experiments at the two cuts separately. Each is identically zero as a polynomial at the two tested lengths by the degree bound. Hence its slope at that cut is zero, as is its constant. In the two-run experiment the slope in each length is unchanged from the corresponding single-run experiment, since the other padding is identity. Thus this experiment is constant and likewise vanishes. Equivalently one may simply vary each run separately after the two single-run tests.

The mixed difference of the four residuals (both runs, either alone, neither) is zero. Insertions crossing an original cut, touching new cells or inside a run depend on only that cut's modification. Every untouched insertion sees identity at all added cells. The separation ensures no insertion touches both changes. Consequently the unpadded residual vanishes for every such word.

## 4. Enlarging the word

For any length above $P$ choose two disjoint segments of length $b+1$, separated on either arc by at least $r-1$ untouched cells. Fix $z$. Replace either segment by a length-$b$ row representing its matrix value at this $z$, possible by condition 2. The replacement coefficients can depend on the evaluation point since we are testing the already formed insertion $Y$, with no derivative taken on a row. Again the mixed difference of the four residuals vanishes. Every term intersecting one chosen segment is unchanged by replacement of the other, and terms outside both are unchanged. Terms are matched by their unchanged neighbourhoods relative to the corresponding segment or gap, including terms crossing a seam. Induction on length gives zero, since all three shortened words have lengths at least $2r$. This holds at every $z$.

This proves the two-length test and the affine identity down to $2r$. Conversely a condition holding eventually gives the two tests at arbitrarily large consecutive lengths. The finitely many remaining lengths $r\le L<2r$ can be imposed directly by linear equations projecting off each nonzero rung, or omitted in an eventual formulation. All-length tests here refer to lengths compatible with the chosen cell.
