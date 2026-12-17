# The local algebraic ground-state test

This appendix derives a familiar consequence of (2) of [proof.md](proof.md). Let $A$ be any number-conserving polynomial in creation and annihilation operators of smooth spin orbitals compactly supported in $B$. With $H_R$ containing the kinetic term on a collar and **bare** Coulomb pairs cut off by the compact shell kernel $g_R$ of [field.md](field.md), we obtain
$$
\lim_{R\to\infty}\omega([H_R,A])=0,\qquad
\lim_{R\to\infty}\omega(A^*[H_R,A])\ge0. \tag{10}
$$
The limits are expectations of form commutators. We assert neither an operator-norm limit of derivations nor construction of a thermodynamic time evolution.

## 1. Finite forms

Take a large box containing $B$ with margin greater than $2R+1$ and use the Neumann kinetic form there. Include the potential from the uniform background with kernel $g_R$, constant on $B$. Background self energy is irrelevant. Commutators with terms wholly outside $B$ vanish. This large-box prescription is independent of further enlargement for each fixed $R$. The kinetic commutator uses only smooth orbital derivatives within $B$, by the one-body identity for second quantization. In particular it is bounded for each polynomial. These statements can first be applied with smooth finite particle vectors and then by form continuity.

Here are useful details to control the forms. All moments needed on any fixed box are just the mean kinetic energy, first two count moments and bare unordered pair energy, which are finite. For a nonnegative bare pair cost $W$, its expectation on a Fock vector $\psi$ is half the integral of $g(x-y)\|a_y a_x\psi\|^2$ including spin sums. This follows directly sector by sector. Applying an annihilator $a(h)$ costs at most a factor $\|h\|^2$ on this bound by anticommutation. For a creator, commute it through the two annihilators. Besides the term with the creator on the left this gives two single-annihilator terms with factors $h(x)$ or $h(y)$. Bound the squared sum by three times the sum of squares. The extra integrals are bounded by a constant times $\|g*|h|^2\|_\infty\langle N\rangle_\psi$, finite for smooth compact $h$. The estimates extend by truncation and hold successively for products since the number-form bound is also preserved. For kinetic energy one may either use the bounded commutator on smooth orbitals or the same argument with one differentiated annihilator. Averaging over a local density matrix preserves the estimates. In particular every polynomial sends the local state to a finite-form, possibly unnormalized, state. All these estimates apply on any fixed enlargement.

## 2. Passage to infinity on a finite-dimensional test space

Fix the span of the finitely many test orbitals. Its gauge-invariant CAR algebra $\mathcal A$ is finite dimensional, and contains square roots and exponentials of its elements when defined by functional calculus. For $C,D\in\mathcal A$ put
$$
L_R(C,D)=\omega(C^*[H_R,D]).
$$
We verify entrywise convergence, so derivatives of curves in this algebra can safely be taken **after** passing to the limit.

The local kinetic and local pair commutators converge by the preceding bounds, since $g_R=g-c/R$ at bounded separations for large $R$. For a fixed exterior collar cutoff take a large cube $B_1$ containing $\bar B$ strictly. Pairs with one argument in $B$ and the other outside $B_1$ act, modulo terms commuting with $D$, as the interior second quantization of the exterior potential **minus its value at the anchor**. Indeed the subtracted piece multiplies $N_B$, which commutes with $D$. The far background can be treated in the same way. The resulting far functions are Cauchy in $L^2$ of the uniform norm on $\bar B$ by [field.md](field.md) (the removed finite local charges are handled inside $B_1$). In the commutator only terms with an argument in $B$ matter. Boundary-crossing kinetic terms have already been dealt with by the orbital derivative identity.

To make the expectation estimate precise, condition on the commuting exterior positions and the count $m$ in $B$. On that sector the operator norm of the interior multiplication by a sum of $m$ values of a function $b$ is at most $m\sup_{\bar B}|b|$. Hence the change in the far part of $L_R(C,D)$ for two cutoffs is bounded by
$$
2\|C\|\|D\|(\mathbb E m^2)^{1/2}
\big(\mathbb E\|b_R-b_S\|_\infty^2\big)^{1/2}.
$$
One may use spectral projections of count and exterior position on a box containing both cutoffs to prove the estimate before removing count truncations. All the tested bounded operators commute with those projections. This proves entrywise convergence to a sesquilinear form $L$. For any trace-preserving operation with Kraus operators $K_j$ in this algebra the energy change is $\sum_j L(K_j,K_j)$ for a finite Kraus list. At finite cutoff this follows from $\sum_j K_j^*K_j=1$ and at infinite cutoff from the bare work identity of [field.md](field.md).

## 3. Two variations

For $X=X^*\in\mathcal A$, use the single Kraus operator $e^{itX}$ with both signs of $t$. The energy derivative at zero vanishes, giving $iL(1,X)=0$ since $L(C,1)=0$. By complex linearity $L(1,D)=0$ for all $D$. Now take
$$
K_1=\sqrt t\,A,\quad K_2=(1-tA^*A)^{1/2},\qquad 0<t\|A\|^2<1 .
$$
The zero operator is trivial. The right derivative of their nonnegative work at zero is
$L(A,A)-L(1,A^*A)/2=L(A,A)$. This proves (10). No differentiability of the infinite state as a function of an interaction parameter has been assumed.
