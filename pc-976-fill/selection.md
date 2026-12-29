# An extremal noise test for the two readings

Use the notation of [the filling theorem](proof.md). The two choices from that paper are a single specified spin lift, and a finite family $\mathcal B$ when the lift is hidden. This section explains both with a common conditional characterization. It also identifies an assumption that limits the interpretation of the optimum.

## S1. What information is fixed

Keep the intrinsic spin metrics, normal observer norm and Clifford contraction $C$ fixed in the comparison of inputs. Write $H$ for the $L^2$ spinor space of one lift and $K$ for the $L^2$ space of spinor one-forms. Then $CC^*=2I_H$ and $F=C\mathcal A$ on $H^1$. Allow **bounded operator errors** $E:H\to K$ such that $CE$ is self-adjoint. This includes changes of the two second forms and normal connection at fixed metric. It also permits nonlocal errors. For a family the errors can be independent and their norm is $\max_\sigma\|E^\sigma\|$. Use the entire affine class of these errors around the initial data. The shifted derivative is closed with compact graph embedding by equivalence of the two graph norms with $H^1$. Its contracted operator stays self-adjoint with compact resolvent. The strict relative projection index against the same reference still exists by the bounded perturbation resolvent identity.

For slot $j=1,2$ define $p_j=\max_\sigma\alpha_j^\sigma$. Among real-valued functions on this error class impose the following three tests.

1. The reading never exceeds $p_j$. For a single lift this uses its signed spectral reading. With a hidden lift one takes the largest available signed bound in that slot.
2. If one lift admits $j$ linearly independent exact zero-derivative states, the reading is at most zero.
3. The reading is Lipschitz with constant at most $\sqrt2$ for the indicated norm.

The second test concerns only **exact** zeros, without any threshold for near-solutions. The signed formulation permits negative values away from the energy hypotheses. On the full affine class one may alternatively replace the first bound by $\max(0,p_j)$ and impose nonnegativity. That convention gives the same optimum at every datum with $p_j\ge0$.

**Theorem S.** The unique pointwise greatest reading is
$$
 \min\{p_j,\sqrt2\min_\sigma d_j^\sigma\}.
$$
For the alternative nonnegative convention take its positive part. In particular (5) is the optimum for the singleton. Both greatest readings are ordered since the two input lists are ordered. For the constant $\sqrt2$ there is a sharpness test on physical spheres.

## S2. Distance with a self-adjoint contraction constraint

For one lift and $d=d_j$, the distance to a derivative having a kernel of dimension at least $j$ is exactly $d$, even subject to $CE=(CE)^*$. An attaining error can have rank at most $2j$. The min–max definition gives the lower bound by testing a subspace of the perturbed kernel. Simply cancelling $\mathcal A$ on a minimizing subspace and setting the error to zero on its orthogonal complement could break the adjoint condition. Here is a completion that avoids that problem.

Write $U=C/\sqrt2$. It identifies $K$ unitarily with $H\oplus\ker U$ via $v\mapsto(Uv,(I-U^*U)v)$. In this identification the first block of $\mathcal A$ is $F/\sqrt2$. The case $d=0$ needs no change. Otherwise let $X\subset H$ be a minimizing $j$-plane, spanned by the first $j$ eigenvectors of $\mathcal A^*\mathcal A$ in the sense of the closed form. Regard $X$ as contained in the first summand of $K$. The contraction $T=\mathcal A|_X/d:X\to K$ has self-adjoint upper corner $B=P_XT$. In $K=X\oplus X^\perp$ write $T=(B,N)^t$. Set $D=(I_X-B^2)^{1/2}$. Since $N^*N\le D^2$, the rule $Y(Dx)=Nx$ defines a contraction into $X^\perp$, extended by zero on $\ker D$. Form
$$
 W=\begin{pmatrix} B&DY^*\\ YD&-YBY^*\end{pmatrix}
    =\operatorname{diag}(I,Y)
      \begin{pmatrix} B&D\\ D&-B\end{pmatrix}
      \operatorname{diag}(I,Y^*).
$$
The middle matrix on $X\oplus X$ squares to the identity. Thus $W$ is a self-adjoint contraction of rank at most $2j$ extending $T$. If $\iota:H\to H\oplus\ker U$ is the inclusion, take $E=-d W\iota$, with the output identified back with $K$. Its contracted part $CE=-\sqrt2 d\,\iota^*W\iota$ is self-adjoint. The new derivative kills $X$ and $\|E\|\le d$, proving equality. At smooth geometric inputs all vectors used in this finite rank construction are smooth by elliptic regularity.

For a family the zero set in test 2 is a union. Changing just one lift gives distance $\min_\sigma d_j^\sigma$ to this union. The same upper bound for readings follows if one only requires Lipschitz comparison with the finite rank test errors constructed above.

## S3. Optimality and the coefficient

The distance to a fixed set is 1-Lipschitz. The signed labels of $F$ change by at most $\|CE\|$ along the unit segment of perturbations. Indeed on a local isolated spectral cluster the first slopes are eigenvalues of the compression of $CE$. This follows by differentiating the finite cluster after polar identification, as in [B5](boosts.md). Multiplicity changes preserve the ordering by the projection index. Integration yields the asserted bound. Thus $p_j$ is $\sqrt2$-Lipschitz. The minimum of two functions with the same Lipschitz bound retains it.

Every reading obeying tests 2 and 3 is bounded above by $\sqrt2$ times the distance in S2. Combining with test 1 gives the theorem, since the minimum attains all three tests. This argument uses the elementary Lipschitz extension bound. The additional ingredient here is its exact distance under the contracted adjoint constraint. The completion uses only the displayed self-adjoint dilation.

For sharpness take the round spheres in [C1](comparison.md) at rest, radius $R$ and $0<k<1$. Each slot is $(1-k)/R$. With fixed metric the derivative difference is multiplication by $(k-k')c_a/(2R)$, whose norm to the one-form space is $|k-k'|/(\sqrt2 R)$. Hence every reading agreeing with these calibrations has Lipschitz constant at least $\sqrt2$. The contraction inequality already supplies precisely that constant.

## S4. Scope

Test 1 is a substantive choice of ceiling. For the family, a max over lifts in a single slot is the smallest bound dominating all the signed readings in that slot. The optimum need not coincide with a reading of any one lift. Neither test 1 nor the use of independent operator errors is implied by the dominant energy condition. In particular, the distance proof allows smoothing finite rank errors that need not be realizable by perturbing a local metric. It supplies no uniqueness theorem restricted to geometric errors alone. It characterizes a measurement rule under explicit tests and does not select a preferred physical observer. The [observer obstruction](boosts.md) explains why unconstrained minimization of this reading cannot supply such a selection.
