# Exact threshold for arbitrarily correlated Gaussian biases in the limiting BB84 experiment

The noise boundary of the Gaussian-affinity construction is unchanged in every finite number of modes, even with different means and different, noncommuting covariance matrices for the two latent Gaussian laws. The underlying scalar experiment is the local binary symmetric / pure-state channel in the [main proof](proof.md). Correlation here concerns the classical biases applied to the raw-bit blocks. The optimal threshold over all one-way protocols remains open.

## A weighted determinant inequality

Let $A_1,\dots,A_r$ be Hermitian positive definite $d\times d$ matrices, let $\theta_i>0$ with $\sum_i\theta_i=1$, and write
$$J_\theta(A_1,\ldots,A_r)
=\log\det\Big(\sum_i\theta_i A_i\Big)-\sum_i\theta_i\log\det A_i.$$
Suppose a positive nondecreasing scalar function $h$ on the relevant spectral interval satisfies
$$1\le h(y)/h(x)\le y/x\qquad (0<x\le y).$$
Then $J_\theta(h(A_1),\ldots,h(A_r))\le J_\theta(A_1,\ldots,A_r)$. No two matrices are required to commute. For increasing spectral functions the ratio condition is also necessary for universal contraction, since two positive scalars of equal weight give $J=\log\cosh((\log y-\log x)/2)$.

To prove the inequality choose an orthonormal eigenbasis of each matrix. Index its vectors across the family by $j$, set $v_j=\sqrt{\theta_i}\,u_{ij}$, let $w_j$ be the corresponding eigenvalue, and put $\omega_j=\|v_j\|^2=\theta_i$. Then $\sum_jv_jv_j^*=I_d$. For $0\le t\le1$ use weights $z_j=w_j^{1-t}h(w_j)^t$ and $S=\sum_j z_jv_jv_j^*$. If $g_j=\log(w_j/h(w_j))$, the derivative of the Jensen gap along this path is
$$-\sum_j g_j(\ell_j-\omega_j),\qquad
\ell_j=z_jv_j^*S^{-1}v_j.$$
The weights $z_j$ and the numbers $g_j$ are each nondecreasing in the original eigenvalue $w_j$.

For any upper subset $H$ of this ordering write $S_H=\sum_{j\in H}z_jv_jv_j^*$, $S_L=S-S_H$, and $T_H=\operatorname{Tr}(S^{-1}S_H)$. As a function of the weights, $T_H$ is nondecreasing in each $z_j$ in $H$ and nonincreasing in each outside it. Indeed, differentiating the trace gives respectively $v_j^*S^{-1}S_LS^{-1}v_j\ge0$ and $-v_j^*S^{-1}S_HS^{-1}v_j\le0$. Set every weight initially to a common positive number between the low and high weights. Then $S$ is that number times the identity, and $T_H=\sum_{j\in H}\omega_j$. Raising the high weights and lowering the low weights proves $\sum_{j\in H}(\ell_j-\omega_j)\ge0$. The total sum of the differences is zero, since both masses are $d$. Summation by parts against the sorted $g_j$ now gives $\sum_jg_j(\ell_j-\omega_j)\ge0$. Integrating the resulting derivative proves contraction. Equal eigenvalues or equal images pose no problem.

More generally, if $0<L\le1$ and $1\le h(y)/h(x)\le(y/x)^L$, then $J_\theta(h(A_i))\le L J_\theta(A_i)$. First apply the preceding inequality to the matrices $A_i^L$ with the function $s\mapsto h(s^{1/L})$. To check $J_\theta(A_i^L)\le L J_\theta(A_i)$ directly, the Cauchy–Binet formula expresses $\det(\sum_j w_j^s v_jv_j^*)$ as a positive sum of exponentials in $s$ (drop zero minors). Its logarithm is convex. Subtracting the linear combination $s\sum_j\omega_j\log w_j$ preserves convexity, and the gap is zero at $s=0$. Sra studied the positive-definite S-divergence, including its contraction for matrix powers. We use the weighted spectral comparison above for a different function fixed by the physical channel. [Sra, *Positive definite matrices and the S-divergence*](https://arxiv.org/abs/1110.1773)

## Application to the Gaussian quantum states

Let $v\ge0$ be a scalar latent variance in the one-mode experiment, with qubit parameters $a=1-2q$ and $b=2\sqrt{q(1-q)}$. The two probability densities proportional to the squares of the nonnegative Wigner functions of the *positive square roots* of the quantum outputs have classical affinity equal to the required Petz affinity. This follows from the Wigner Hilbert–Schmidt isometry and $\operatorname{Tr}[(\sqrt{\rho})^2]=1$. Their rescaled position means equal the latent means. Their position variance is $N(v)$ with
$$N(v)-v=\frac1{b^2}-\frac{a^2}{2b^2[1+\sqrt{1-a^2/(1+b^2v)}]}.$$
The momentum mean is zero and its variance is positive. The position and momentum parts factor. Bob's classical position variance is $S(v)=v+B$ with $B=1/a^2$. [One-mode derivation](proof.md#sharpness-for-the-single-mode-gaussian-affinity-test) · [Gaussian quantum overlaps](https://arxiv.org/abs/0708.2343)

Take $d$ independent copies of the limiting physical channel, and let the latent vector have any Gaussian law $N(\mu,V)$ with a real positive semidefinite covariance. Apply an orthogonal rotation that diagonalizes this particular $V$ simultaneously to the position and momentum modes. The isotropic base thermal noises and the common position-displacement coefficient are invariant under this rotation. In the rotated coordinates the modes are independent, so the squared square-root Wigner density again factors into a position law and a momentum law. Returning to the original coordinates, its position law is $N(\mu,N(V))$ by spectral calculus. Bob's position law is $N(\mu,V+BI)$. Each hypothesis can use its own diagonalizing rotation in this derivation. Both resulting laws are then compared in the same original basis.

For $q\ge(2-\sqrt3)/2$ and $q<1/2$, $N(v)-v$ is nondecreasing in $v$ and bounded above by $(1-a^2/4)/b^2\le B$. Thus $N(v)\le S(v)$. For $v_2\ge v_1$ we have $N(v_2)-N(v_1)\ge v_2-v_1$, giving $N(v_2)/N(v_1)\ge S(v_2)/S(v_1)$. Since $N$ is strictly increasing, the function $h$ defined by $h(N(v))=S(v)$ meets the spectral ratio condition.

For two position laws set $X_i=N(V_i)$, $Y_i=V_i+BI=h(X_i)$ and $\delta=\mu_1-\mu_2$. Their classical centered affinity factor is $\exp[-J_{(1/2,1/2)}(X_1,X_2)/2]$. The determinant inequality shows that it cannot exceed Bob's corresponding factor. Their mean factor is $\exp[-\delta^T(X_1+X_2)^{-1}\delta/4]$. Each $X_i\preceq Y_i$, so the same comparison holds for the mean factor. Multiplying by the momentum affinity, which is at most one, proves $C_E\le C_B$ for *every* Gaussian pair of latent input laws in every finite dimension.

Below this boundary a single Gaussian mode already achieves $C_E>C_B$. This gives an exact threshold for the multimode Gaussian affinity test. For common bit error $e_b$ and phase error $e_p$ across all the modes, the same proof gives the exact boundary $x+y-1=xy/4$ with $x=(1-2e_b)^2$ and $y=(1-2e_p)^2$. The argument uses the affinity at order $1/2$. It does not establish a converse for unrestricted input laws, general one-way key rate, or every asymmetric hypothesis-testing exponent.

## Independent checks

The determinant comparison was tested on 216 weighted Hermitian examples, 2,448 upper spectral cuts and 144 exact rational cases. The physical calculation covered 280 Gaussian pairs, including 240 with noncommuting covariance matrices. A separate computation built the joint quantum density matrices in a common two-mode Fock basis by Gauss–Hermite mixing of independently displaced thermal states. Direct positive matrix square roots gave the predicted affinities at three error rates and two truncations. These finite comparisons support the analytic argument. [Determinant and Gaussian checks](multimode-verification.json) · [Direct two-mode calculation](verify_two_modes.py) · [Two-mode results](two-mode-verification.json)

## Displacement at every Chernoff order

One part of the preceding comparison extends to all orders $0<s<1$. Keep the two Gaussian latent covariances fixed and write $Q_s=\operatorname{Tr}(\rho_1^s\rho_2^{1-s})$ for Eve and $C_s=\int p_1^s p_2^{1-s}$ for Bob. Let the subscript zero denote coincident means. Throughout the side $x+y-1\le xy/4$ of the error plane, with $x,y\in(0,1)$ as above,
$$Q_s/Q_{s,0}\ \le\ C_s/C_{s,0}.$$
Thus for any finite number of modes, correlations and unequal covariances, each displacement suppresses the quantum power overlap at least as strongly as the classical one. For equal covariances the centered factors are one. For unequal covariances the statement at general $s$ concerns the displacement factor; the full (unnormalized) comparison above was proved at $s=1/2$.

Here is the proof. Set $b^2=1-y$, $B=1/x$, and let $z=\sqrt{y/(1+b^2 v)}\in(0,1)$ for a single-mode latent variance $v$. In a thermal eigenbasis the normalized power $\rho^s/\operatorname{Tr}\rho^s$ multiplies both oscillator variances by $d_s=z\coth(s\,\operatorname{arctanh}z)$, since it replaces the thermal ratio $(1-z)/(1+z)$ by its $s$-th power. Write $N_s(v)=s(v+1/b^2)d_s$. For all $v\ge0$,
$$N_s(v)-v\le B_s:=\frac{1-y(1-s^2)/3}{1-y}.$$
Indeed, writing $g(z)=s z\coth(s\,\operatorname{arctanh}z)$ and $A=(1-s^2)/3$, this is equivalent to $g(z)\le H(z)=1-Az^2$. The differential equation
$$z(1-z^2)g'=(1-z^2)g+s^2z^2-g^2$$
gives
$$z(1-z^2)(H-g)'=(1-z^2-H-g)(H-g)+A(1+A)z^4.$$
The functions are even analytic at zero with value one there. Matching coefficients gives $H-g=A(1+A)z^4/5+O(z^6)>0$ near zero. At any later first zero in $(0,1)$ the derivative would be strictly positive, ruling out that zero. The limit of the offset as $v\to\infty$ is $B_s$ by the same expansion.

For $t=1-s$ and the two latent covariances $V_1,V_2$, the sum of powered Wigner position covariances, rescaled by $st$ and the squared signal displacement coefficient, is $M_E=tN_s(V_1)+s N_t(V_2)$. Bob's corresponding matrix is $M_B=tV_1+sV_2+BI$. The scalar estimate applied separately by spectral calculus gives
$$M_E\preceq tV_1+sV_2+(t B_s+s B_t)I,\qquad
t B_s+s B_t=\frac{1-y(1-st)/3}{1-y}\le\frac{1-y/4}{1-y}\le B.$$
The displacement factors are $\exp[-st\,\delta^T M^{-1}\delta/2]$ in both cases, with their respective $M$. This proves the claim without any common eigenbasis. Below the boundary the equal-variance one-mode example reverses the comparison at $s=1/2$. [Gaussian power overlap](https://arxiv.org/abs/0708.2343)

Checked the scalar barrier on 100 rational input triples with Arb intervals. Ten additional two-mode Fock calculations compare the predicted displacement factors against independently computed matrix powers of the centered and shifted density operators at five orders. [Verification program](verify_displacement.py) · [Results](displacement-verification.json)
