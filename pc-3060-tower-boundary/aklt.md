# Paired AKLT cells and an exact count of Hermiticity obstructions

## 1. No range increase for Hermitian terms

Use the spin-one AKLT matrices $A^+=\sqrt2 E_{12}$, $A^-=-\sqrt2 E_{21}$, $A^0=\operatorname{diag}(-1,1)$. The on-site ladder is the alternating sum of $|+\rangle\langle-|$. Its exponential changes the plus tensor on consecutive sites to $A^+ + z A^-$ and $A^+-z A^-$ respectively. Take their two-site cell and use the notation of [the proof](proof.md) on the resulting nine letters. Let $Z=\operatorname{diag}(1,-1)$.

The cell row space is
$$
 R_1=\operatorname{Mat}_2(\mathbb C)+z\,\operatorname{span}\{Z,E_{21}\}.
$$
Indeed $00$ gives identity, $+-,-+$ the two diagonal units up to constants, and $++$ gives $2z Z$. The two words with a plus and a zero separate $E_{12}$ and $z E_{21}$, while a minus with a zero gives $E_{21}$. In particular we may take $e=1,b=2,G=Z$. Products give exactly
$$
 R_j=\operatorname{Mat}_2(\mathbb C[z]_{\le j-1})+
 z^j\operatorname{span}\{Z^j,E_{21}\},\qquad j\ge1 . \tag{A}
$$
Use a constant matrix followed by top letters and identity padding for degrees below $j$. Products with two $E_{21}$ factors separated by diagonal factors vanish at the top.

The top test in (C) of [the boundary proof](boundary.md) forces the degree-$j$ coefficient to lie in the displayed span by multiplying back by $Z^{-p}$. Thus $j_0=1$. The mixed transfer matrix at $y=z=0$ has eigenvalues $9,1,1,1$, so $q=0$. For every density of range $r\ge2$ **cells**, if a decomposition with individual tower eigenvectors exists at any bounded range, it exists on $r$ cells. This holds separately for both versions of the summand condition. At $r=1$ the Hermitian test also needs just one cell. Indeed strip (B) once more from $m=1$ to $0$. The same identity-row contraction gives $X_1=X_0 A$, with $X_0$ a constant virtual matrix by the top test on degrees. The vanishing Gram defect and invertible mixed transfer force $I\otimes X_0=\overline{X_0}\otimes I$, so $X_0$ is a real scalar and $Y=0$.

A density invariant under one **spin** translation is included by summing the two starting offsets within a cell and padding them to the same width. The test then applies to this input with its actual blocked range. If needed, averaging the resulting decomposition with its one-spin shift restores one-spin covariance because that shift preserves every rung up to phase. No equality between cell and microscopic range is implied.

## 2. Counting independent obstructions

Here the input space allows arbitrary translation-invariant densities on **cells**. Let $\mathcal C_r$ be the real space of Hermitian density sums of range at most $r$ cells admitting a bounded-range decomposition into possibly non-Hermitian individual eigenoperators. Let $\mathcal H_r$ impose Hermitian summands as well. All equalities are for all sufficiently long paired rings. For $r=j+1\ge2$,
$$
 \boxed{\dim_{\mathbb R}(\mathcal C_r/\mathcal H_r)=6j^2+4j.} \tag{D}
$$
This is a count inside $\mathcal C_r$, not an assumption that all flat parents belong to it. It does not impose one-spin translation symmetry on the density.

To see this, subtract scalars. By the range result use a boundary $X=B A^{[j]}$ with unrestricted physical matrix $B$. The insertion
$Y=XA-AX$ satisfies the row condition since all its rows are in $R_{j+1}$. Its Gram defect is $\Delta T-T\Delta$ with $\Delta=\Delta_j$ of the boundary proof. It is therefore realizable by a **Hermitian** interaction exactly when the defect $\Delta$ commutes with $T$.

The possible $\Delta$ before this commutation condition form the anti-fixed real subspace of
$$
 \mathcal V=\overline{R_j}(y)\otimes R_j(z)
$$
under the antilinear exchange of the two factors (conjugate coefficients and exchange variables and virtual legs). In fact an arbitrary element of $\mathcal V$ is a linear combination of $\overline{A_u}(y)\otimes A_v(z)$, so is obtained from the first part of the defect with suitable entries of $B$. Subtracting its exchange realizes every anti-fixed element. The commutant constraint is preserved by the exchange since $T$ is fixed. The real dimension of this anti-fixed space thus equals the complex dimension of the constrained space, by decomposition into fixed and anti-fixed parts and multiplication by $i$.

For fixed $Y$ any two primitives differ by $c A^{[j]}$ with constant complex $c$. Indeed their difference $W$ satisfies $W A=A W$. Slide it past $j$ letters to obtain $W A^{[j]}=A^{[j]} W$. Evaluating on the identity word in either block gives $W_v=C A_v=A_v C$ for one matrix $C$ commuting with all constant matrices. The scalar is polynomial by that same identity word and has degree zero by the invertible top word and the degree bound. Thus the defect is defined modulo $i\mathbb R T^j$, one real dimension. Changing a Hermitian density representing the same sum adds only a Hermitian discrete difference, whose primitive contributes zero Gram defect. Conversely any allowed defect is realized by a Hermitian density as above, and the kernel after taking this quotient is precisely $\mathcal H_r$ by the two boundary tests. This establishes the dimension rule used next.

In virtual order $11,12,21,22$ the transfer on the even pair $11,22$ is
$$
 \begin{pmatrix}5+4yz&4\\4(1+yz)&5+4yz\end{pmatrix},
$$
and on the odd pair $12,21$ it is $(1-4yz) I$. This follows by multiplying the two staggered one-spin transfer matrices. Over $\mathbb C(y,z)$ the blocks have disjoint spectra (subtract the odd scalar and take the determinant). Consequently a commuting polynomial matrix has precisely the shape
$$
 \begin{pmatrix}
 a&0&0&b'\\
 0&c&d&0\\
 0&f&g&0\\
 (1+yz)b'&0&0&a
 \end{pmatrix}.
$$
In particular the coefficients are polynomial since the upper-right entry itself is $b'$.

Use (A) in each factor. All degrees are at most $j$ in each variable. The $y^j$ coefficient must have zero upper-right two-by-two block and the bottom-right block must equal $(-1)^j$ times the top-left. Its lower-left block is free. The $z^j$ coefficient has the corresponding restriction on the second leg. These two tests exactly describe membership in $\mathcal V$, since imposing a subspace on each separate tensor factor imposes their tensor product. Thus

* $a$ has $(j+1)^2$ free coefficients.
* $b'$, $c-(-1)^j a$ and $g-(-1)^j a$ each have bidegrees at most $(j-1,j-1)$.
* $d$ has bidegree at most $(j-1,j)$ and $f$ at most $(j,j-1)$.

The complex dimension is $(j+1)^2+3j^2+2j(j+1)$. Subtracting the scalar freedom gives (D).
