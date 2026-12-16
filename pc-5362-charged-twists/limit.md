# 7. A sharp limit of the two-point estimate

For arbitrary pair coefficients the exponent \(3/2\) is sharp **for the input consisting solely of a bounded cross spectrum**, even with a continuous positive scalar spectrum. The proof does not produce a spin-chain ground state.

Fix \(1<\alpha<3/2\), set \(\delta=3/2-\alpha>0\), and take all dyadic \(R=2^m,\ m\ge1\). Use the classical [Rudin–Shapiro polynomials](https://arxiv.org/abs/2311.04395). Starting at \(P_1=Q_1=1\) form
\[
 P_{2R}=P_R+z^R Q_R,\qquad Q_{2R}=P_R-z^R Q_R.
\]
The coefficients are signs and on the circle \(|P_R|^2+|Q_R|^2=2R\) by induction. Let \(\varepsilon_{R,k}\) denote the coefficient of \(z^k\) in \(P_R\). Choose \(\eta>0\) with \(2\eta\sum_R R^{-\delta}<1/2\). Define a spectrum
\[
 f(z)=1+2\eta\operatorname{Re}\sum_R R^{-\delta}
                    z^R P_R(z)/\sqrt{2R}.
\]
The series converges uniformly, \(1/2<f<3/2\), and the positive Fourier coefficients are \(c(R+k)=\eta R^{-\delta}\varepsilon_{R,k}/\sqrt{2R}\), \(0\le k<R\). Thus these correlations obey both the bounded-multiplier and vanishing square-tail properties. Choose \(j_{R+k}=-(R+k)^{-\alpha}\varepsilon_{R,k}\). Every summand of (4) with this input is nonnegative. For \(a=1,\ L=R\) and \(R\le r<2R\), the two ramp windows are disjoint and \(F_R(r)=2R\) by the roots-of-unity sum. Just this interval contributes at least
\[
 4R\cdot R\cdot (2R)^{-\alpha}\eta R^{-\delta}/\sqrt{2R}
 = 2^{3/2-\alpha}\eta .
\]
The formal twist cost therefore stays away from zero on a subsequence. At each fixed length the sum is absolutely convergent.

To extend the rough-coefficient result to smaller exponents one must exploit further structure, for instance a relation between the couplings and their ground-state correlations. The positivity of a single scalar spectral density does not suffice.
