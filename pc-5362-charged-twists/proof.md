# A bounded cross spectrum and local twists on a long-range spin chain

Denis Titov (Independent researcher) · PC-5362

## 1. Result

Use an infinite chain of identical finite cells. Let the state and interaction be translation invariant. Let \(Q\) be a bounded integer-spectrum cell charge generating an on-site circle symmetry, with invariant state and neutral interaction terms. Group averaging gives neutral terms if necessary. Assume bounded body order and the shell bound in [PC-5362](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5362) with \(\alpha>1\). Assume \(\nu=\omega(Q_0)\notin\mathbb Z\).

**Theorem.** No ground state with these properties satisfies the uniform local gap inequality of the card in any of the following cases.

1. All the interacting terms have at most two sites, with arbitrary coefficients subject to the shell bound, **including \(\alpha=3/2\)** and all larger exponents.
2. For each charge-transferring two-site matrix coefficient, the sequence on \(R\le r<2R\) is of size and total variation \(O(R^{-\alpha})\) on each dyadic interval, for **every \(\alpha>1\)**. One can first extract fixed or scale-dependent plane-wave modulations as specified below. This covers exact power-law spin exchange throughout the requested range.
3. More generally one has the many-site criteria in [Section 5](slices.md), including interactions coupling separated finite blocks. There is no diameter restriction on the two sides of a slice.

The first and second tests may be used on separate contributions to the same Hamiltonian, and neutral spectators require care as explained below. These are sufficient conditions. No assertion of a physical transition at \(3/2\) is intended.

For an explicit class **with the anomaly in the question**, take one spin \(S\in\frac12+\mathbb Z_{\ge0}\) per cell with spin rotations and one-site translations. The \(\pi\)-rotations about two orthogonal axes commute on observables and anticommute in their one-cell lifts. Their finite subgroup has nontrivial projective class. By the translation slant calculation of [Kapustin and Sopenko, Eq. (17)](https://arxiv.org/abs/2401.02533), the restricted \(H^3\) class is nonzero. A rotation-invariant state has \(\nu=S\) for \(Q=S^z+S I\). Hence for instance isotropic Heisenberg exchange with \(J(r)=c/r^\alpha\) of either sign is covered for every \(\alpha>1\). Only the charge selection and the fractional expectation are needed for the twist. We do not assert that arbitrary fractional expectations themselves define anomalous actions.

The argument is in infinite volume. It assumes neither finite-ring ground states nor bounds on their entanglement. We use the local twist in the tradition reviewed by [Tasaki](https://arxiv.org/abs/2202.06243). The new step proposed here is to control the signed twist sum by the cross spectrum forced by a hypothetical gap.

## 2. The gap bounds translated correlations

Write \(J=\sup_i\sum_{X\ni i}\|h_X\|<\infty\), \(p=\sup_X|X|\), and use \(\tau_j\) for translation. Suppose for contradiction there is \(\gamma>0\) with
\[
 \gamma\omega(A^*A)\le\omega(A^*[H,A])\qquad(\omega(A)=0).
\]
For every norm-at-most-one operator \(O\) on at most \(q\) cells put \(O^\circ=O-\omega(O)\). In the ground-state representation with vector \(\Omega\),
\[
 \left\|\sum_j c_j\tau_j(O^\circ)\Omega\right\|^2
 \le K_q \sum_j |c_j|^2,\qquad K_q=4qJ(pq+q^2)/\gamma. \tag{1}
\]
Indeed put \(A=\sum c_j\tau_j(O^\circ)\). Stationarity identifies the expected double commutator \(\omega([A^*,[H,A]])\) with the sum of the two nonnegative energy forms for \(A,A^*\). For a given \(X\), the inner and outer translates can contribute only if the inner meets \(X\) and the outer meets \(X\) **or the inner translate**. To control the latter case separately, write \(Y_j=j+\operatorname{supp}O\). For fixed inner \(j\), the sum over \(X\) meeting \(Y_j\) is at most \(qJ\). There are at most \(pq+q^2\) outer translates meeting \(X\cup Y_j\). For fixed outer \(i\), the \(X\)-overlap case costs at most \(qJ\cdot pq\) and the \(Y_j\)-overlap case at most \(q^2\cdot qJ\). Each double commutator has norm at most \(4\|h_X\|\). Schur's bound therefore proves (1).

For any two such operators \(U,V\), define
\[
 c(r)=\omega(U^\circ\,\tau_r(V^\circ)).
\]
The cross-Gram operator of the two translated families for \(U^*,V\) is a bounded convolution on \(\ell^2(\mathbb Z)\). Its Fourier multiplier is in \(L^\infty(\mathbb T)\), of norm at most \(K_q\). Equivalently one can take finite wave packets and their Fejér sums. With normalized Haar measure,
\[
 \|c\|_{\ell^2}\le K_q,\qquad
 \left|\sum_r a(r)c(r)\right|\le K_q
 \left\|\sum_r a(r)e^{ir\theta}\right\|_{L^1(d\theta/2\pi)}. \tag{2}
\]
This bound is uniform even if the cells of a single factor are far apart. For a fixed pair, the \(\ell^2\) tail tends to zero. [Section 6](uniform.md) proves the uniform version for two *separated* variable shapes.

## 3. The local twist must cost energy

Use \(\theta_L(j)=2\pi\min(1,\max(0,j/L))\) and
\[
 T_L=\prod_j e^{i\theta_L(j)Q_j}.
\]
All but finitely many factors are the identity. Translation by one multiplies \(T_L\) by \(e^{-2\pi i \bar Q_L}\), with \(\bar Q_L=L^{-1}\sum_{j=1}^L Q_j\). By (1),
\(\|(\bar Q_L-\nu)\Omega\|=O(L^{-1/2})\).
The scalar Lipschitz bound for the exponential and translation invariance imply
\[
 |1-e^{-2\pi i\nu}|\,|\omega(T_L)|
 \le 2\pi\|(\bar Q_L-\nu)\Omega\|\longrightarrow0 .
\]
The gap applied to the centered twist and its adjoint gives
\[
 E_L=\omega(T_L^*[H,T_L]+T_L[H,T_L^*])
 \ \ge\ 2\gamma(1-|\omega(T_L)|^2)=2\gamma-o(1). \tag{3}
\]
All sums for a fixed \(L\) converge absolutely by \(J<\infty\).

## 4. Two-site terms

Expand a pair term into matrix units in a \(Q\)-basis and retain the neutral pairs by the circle symmetry. The number of types is finite. Terms with individually zero charges do not change. For one type with charges \(a,-a,\ a\ne0\), the expectation of either factor vanishes. Denote its coefficient by \(j_r\) with \(r>0\) and its correlation by \(c(r)\). Its exact contribution to \(E_L\) is
\[
 -2\sum_{r>0} j_r c(r) F_L(r),\qquad
 F_L(r)=\sum_x[1-\cos(a(\theta_L(x+r)-\theta_L(x)))] . \tag{4}
\]
Conjugate terms make the energy real. It is essential to keep the sum signed for the second test.

Let \(R=1,2,4,\ldots\), \(I_R=[R,2R)\cap\mathbb Z\) and \(M_L(R)=\min(R^2/L,L)\). Then
\[
 \sup_{I_R}|F_L|+\operatorname{Var}_{I_R} F_L\le C_a M_L(R). \tag{5}
\]
When \(R\le L\) use the Lipschitz ramp, at most \(2L\) contributing shifts, and the quadratic cosine bound. For variation, each increment of \(r\) changes the phase by \(O(1/L)\) on at most \(L\) shifts, with sine \(O(R/L)\) along that change. When \(R>L\), the two nontrivial windows are disjoint, giving a constant in \(r\).

**Arbitrary coefficients.** By Cauchy–Schwarz the shell contribution without the prefactor is at most
\[
 C M_L(R)R^{1/2-\alpha}\|c\|_{\ell^2(I_R)} .
\]
For \(\alpha\ge3/2\) the dyadic weights are bounded by \(C\min(R/L,L/R)\), with bounded sum. Split off finitely many fixed shells and use the vanishing \(\ell^2\) tail on the rest. This yields \(E_L\to0\) even at equality.

**Regular or modulated coefficients.** On each interval allow \(j_r=\sum_\lambda e^{i\lambda r} b_\lambda(r)\) with
\(\sum_\lambda(\sup|b_\lambda|+\operatorname{Var} b_\lambda)\le C R^{-\alpha}\).
Modulation only translates a Fourier polynomial. Summation by parts and the \(O(\log(2R))\) normalized \(L^1\) norm of each interval exponential sum (integrate \(\min(R,C/|\theta|)\)) bound the Fourier norm of \(j_rF_L(r)\) on the interval by
\[
 C M_L(R) R^{-\alpha}\log(2R).
\]
Apply (2). The dyadic sum vanishes for every \(\alpha>1\) by domination by \(C R^{1-\alpha}\log(2R)\) and convergence on each fixed shell. Both conclusions contradict (3).
