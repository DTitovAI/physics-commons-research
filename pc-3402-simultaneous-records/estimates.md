# A combined entropy and spin-variance estimate

This continues [the theorem and notation](proof.md). All traces below use the physical conditional state unless indicated. Let
$$
 \Sigma=\bigotimes_i x_i,\quad D=D(\Gamma\|\Sigma),\quad
 V_a=\langle S_a^2\rangle-\langle S_a\rangle^2,\quad V=V_X+V_Y+V_Z.
$$
Write $\mathcal L$ for the conditional Itô drift at the current states. The main functional is $F=D+V/M$. The entropy alone can incur a prohibitive positive term $2s^2 V_Z$. The record supplies a negative term in the variance of the measured spin.

## 1. Product fluctuations seen through relative entropy

For Hermitian $A=\sum_i a_i$, where each summand acts at one site with $\|a_i\|\le b$, let $A_c=A-\operatorname{tr}(\Sigma A)I$. Then
$$
 \operatorname{tr}\Gamma A_c^2\le16Mb^2(D+1). \tag{8}
$$
Indeed, under $\Sigma$ the spectral distribution of $A_c$ is a convolution of independent centered variables bounded by $2b$. For $b>0$, Hoeffding's exponential bound and an auxiliary standard Gaussian $N$ give
$$
 \operatorname{tr}\Sigma e^{A_c^2/(16Mb^2)}
 =\mathbb E_N\operatorname{tr}\Sigma e^{N A_c/(\sqrt{8M}b)}
 \le\mathbb E_N e^{N^2/4}=\sqrt2 .
$$
For $B=A_c^2/(16Mb^2)$, nonnegativity of relative entropy against the state proportional to $\exp(\log\Sigma+B)$ gives
$\langle B\rangle\le D+\log\operatorname{tr}\exp(\log\Sigma+B)$.
Golden–Thompson and the preceding bound prove (8), including when $\Gamma$ does not commute with $A$. The case $b=0$ is immediate.

Write $Q=\sqrt{M(D+1)}$. In the seminorm $|A|_\Gamma=(\operatorname{tr}\Gamma A^*A)^{1/2}$ the bound reads $|A_c|_\Gamma\le4bQ$. Centering instead by the actual expectation only reduces the norm. For sums $A,B$ with bounds $a,b$, also
$$
 |AB-\operatorname{tr}(\Sigma A)\operatorname{tr}(\Sigma B)I|_\Gamma\le8MabQ. \tag{9}
$$
Expand as $A B_c+\operatorname{tr}(\Sigma B) A_c$ and use $\|A\|\le Ma$.

## 2. Entropy drift

For the calculation take $\Gamma$ strictly positive. The end of this note removes the restriction. Since $\log\Sigma=\sum_i(\log x_i)_i$, its local terms have norm at most $L_0$. We claim
$$
 \mathcal L D\le-\kappa D+32 H L_0(D+1)+2s^2 V_Z+2s^2 M L_0. \tag{10}
$$

*Common unitaries and the interaction.* Identical unitary conjugations leave $D$ invariant, including the observed Stratonovich rotation. After subtracting the effective Hamiltonians in (3), the residual Hamiltonian is, up to a scalar,
$J\{(S_Y)_c,(S_Z)_c\}/(2M)$. Hence the residual drift is bounded in absolute value by the expectation of its commutator with $\log\Sigma$ in modulus. Each $i[S_a,\log\Sigma]$ has zero product mean by commutation of $x_i$ with $\log x_i$, with single-site terms of norm at most $2L_0$. For the four resulting products use the following sharper version of (8) for both factors. The centered variable for a summand of norm $b$ has **range length at most $2b$**. Thus Hoeffding gives $\mathbb E e^{t A_c}\le e^{Mt^2b^2/2}$ under the product spectral law. Repeating (8) with denominator $4Mb^2$ and Gaussian scale $1/(\sqrt{2M}b)$ gives $|A_c|_\Gamma\le 2bQ$. Cauchy–Schwarz for the trace now gives $4\cdot2Q\cdot4L_0Q\cdot |J|/(2M)=16|J|L_0(D+1)$, sufficient for (10).

*Local measurement.* Under a single channel with frozen $L=l_i Z_i$, the two states are updated with the same raw record and the same instrument. Its effective Kraus operator over time $v$ is $K_y=\exp(Ly-L^2v)$ relative to a centered Gaussian of variance $v$. Integrating $K_y^*K_y$ gives $I$. For inputs $\Gamma,\Sigma$, the data-processing inequality for the joint classical outcome and quantum posterior gives
$$
 D(\Gamma\|\Sigma)\ge D(p_\Gamma\|p_\Sigma)
 +\int p_\Gamma(dy)\,D(\Gamma_y\|\Sigma_y).
$$
The reference posterior is still a product. Normalizing $K_y\rho K_y^*$ gives by Itô's rule drift $\mathcal D_L(\rho)$ and diffusion $\mathcal H_L(\rho)$ against the record minus that state's predicted drift. Under the physical record law the reference innovation thus contains precisely the drift correction in (3). The instantaneous drift of the posterior relative entropy is nonpositive by differentiation at $v=0$. This differentiation at faithful inputs follows also by Taylor expansion on $|y|\le v^{1/4}$, with exponentially small tails since log inverse eigenvalues of normalized posteriors grow at most linearly in $|y|+v$ for fixed inputs and $L$. Freezing here computes a single Itô generator at the present pair. Time-dependent adapted coefficients have the same local generator at almost every time. Different innovation noises have zero mutual covariation.

*Replacement.* The tangent in the two arguments is $\kappa(T_i\Gamma-\Gamma,T_i\Sigma-\Sigma)$ for each $i$. By joint convexity it contributes at most $\kappa(D(\Gamma_{-i}\|\Sigma_{-i})-D)$. Summing gives at most $-\kappa D$. In fact, writing $S$ for von Neumann entropy, $\sum_i S(\Gamma_{-i})\ge (M-1)S(\Gamma)$ by the chain rule and strong subadditivity. In each chain ordered by site, omitting a preceding system can only increase conditional entropy. Each local log-reference term occurs $M-1$ times in the sum.

*Informative collective measurement.* Only $\Gamma$ responds directly. For $L=sS_Z$ let $A=L-\langle L\rangle I$. In an eigenbasis of $\Gamma$ with eigenvalues $p_i>0$, the drift of $\operatorname{tr}\Gamma\log\Gamma$ is
$$
 2\sum_i p_i |A_{ii}|^2+
 \sum_{i<j}4p_i p_j
 \frac{\log p_i-\log p_j}{p_i-p_j}|A_{ij}|^2
 \le 2\operatorname{tr}\Gamma A^2 .
$$
The ratio is interpreted continuously. Indeed the second derivative in the diffusion direction uses the divided differences of $\log$, with off-diagonal weight $(p_i+p_j)^2$, while $\mathcal D_L$ subtracts $(p_i-p_j)^2$ times that same divided difference. The upper bound follows by integrating $1/x$ between the two eigenvalues and bounding this convex function by its secant. The cross entropy term contributes $-\langle\mathcal D_{sS_Z}(\log\Sigma)\rangle$, at most $2s^2ML_0$ since both commutators hit the same site. There is no shared informative diffusion in (3). This proves (10).

## 3. Total spin variance

The companion estimate is
$$
 \mathcal L V\le -2\kappa V+6\kappa M+1200H^2 M(D+1)
 +4s^2M^2-4s^2 V_Z^2. \tag{11}
$$
The common rotation cancels in the sum of the three variances by orthogonal invariance. The reset drift for each spin is $-2\kappa(V_a-M)$, since it damps $S_a$ at rate $\kappa$ and each distinct-site product at rate $2\kappa$.

For each $a$ let $U_a=i[H_M,S_a]+\sum_i\mathcal D_{l_i Z_i}(S_a)$. Its local part is a sum with single-site norms bounded by $2H+2H^2\le4H^2$. The interaction part is $J/(2M)$ times four products of sums with respective local norm bounds 1 and 2, by the commutator rule. Thus after subtracting its actual expectation, $U_a$ has seminorm at most $(16H^2+32H)Q\le48H^2Q$ by (8),(9). For a Hermitian observable the variance drift from these generators is the symmetrized covariance with $U_a$, plus the squared-commutator contributions $\sum_i\langle [l_iZ_i,S_a]^*[l_iZ_i,S_a]\rangle$, minus the squares of the local innovation coefficients of its mean. This follows by expanding the double commutator on $S_a^2$ and applying Itô to $\langle S_a\rangle^2$. For the three spins together an upper bound is
$3\cdot 2\cdot 4Q\cdot48H^2 Q+12H^2M\le1200H^2M(D+1)$.

The collective dissipator annihilates $S_X^2+S_Y^2+S_Z^2$ by the spin commutation relations. It damps $S_X,S_Y$ at rate $2s^2$. Hence the positive contribution from the mean squares is $4s^2(\langle S_X\rangle^2+\langle S_Y\rangle^2)\le4s^2 M^2$, by the Bloch ball for the averaged marginal. The $S_Z$ mean has innovation coefficient $2s V_Z$. Keep the negative square from this component and drop the other two negative squares. This proves (11).

## 4. Uniform bounds and conditioning

Combine (10) and (11), using $2z-4z^2\le1/4$ for $z=V_Z/M$. This gives
$$
 \mathcal L F\le-\lambda F+C_0+6\kappa+(17/4+2L_0) M s^2. \tag{12}
$$
From (8), $F(0)\le49D_0+48$. Integration with the exponential factor gives $\mathbb E D/M\le d_*$ at every time.

For justification at the boundary, work first with a faithful input and stop before any loss of rank. With records fixed, the unnormalized equation has the linear homogeneous evolution $G\rho G^*$ plus the source $\kappa\sum_i T_i(\rho)$. Here the invertible propagator solves the matrix Itô equation with noise terms $l_i Z_i\,dU_i$, $s S_Z\,dU^0$, $-iS_R\,dB$ multiplying on the left and drift
$-iH_M-\frac12(\sum_i l_i^2 I+s^2S_Z^2+S_R^2+\kappa M I)$
multiplying on the left. Variation of constants and iteration of the positive source preserve positivity and dominate the homogeneous term. Normalization yields (2). The construction works with the adapted controls held along the path. Equivalently the normalizing trace is the strictly positive stochastic exponential solving the trace equation with these bounded signal coefficients on each finite interval. Invertibility of the homogeneous flow follows by Itô's product rule with its inverse. Therefore faithful inputs stay faithful on finite intervals. One can integrate (12) up to the localization times and use Fatou. For arbitrary input first mix with the maximally mixed state, then pass to the limit by finite-time SDE stability at fixed $M$ and continuity of entropy on finite-dimensional states with $\Sigma\ge\delta^M I$. All constants in (12) are unchanged.

For any disjoint site blocks the sum of their relative entropies to their product references is bounded by $D$ by subadditivity. Exchangeability in law and quantum Pinsker thus give
$\mathbb E\|\Gamma^{(k)}-\bigotimes_{i\le k}x_i\|_1^2\le 2Md_*/\lfloor M/k\rfloor$.
For the controller coupling set
$$
 P=M^{-1}\sum_i\mathbb E\|x_i-q_i\|_{\rm HS}^2,\qquad
 \mathbb E\|\bar x-m\|_{\rm HS}^2\le2P+2/M. \tag{13}
$$
The inequality follows by conditional independence of the $q_i$ given $B$ and Jensen's inequality. The additional drift of (3) due to the record correction has Hilbert–Schmidt norm at most $8H^2\|\Gamma_i-x_i\|_1$. The rotations cancel. Differentiating $P$, the Lipschitz drift costs at most $3LP+L(2P+2/M)$, the diffusion costs $L^2P$, and the correction costs $P+128H^4d_*$ by the one-site bound. Therefore $P'\le-\alpha P+2L/M+128H^4d_*$. Since $P(0)=0$, $P\le p_*$. A product telescoping sum now proves (6).

To prove (7), use the conditional exchangeability of the full system given the permutation-invariant shared records. Replace the first block by the average over ordered distinct $k$-tuples **before** conditioning, and apply (6) inside this average. In the average of products of the $q_i$, sampling with replacement changes the trace norm by at most twice the collision probability, at most $k(k-1)/M$. The new product is $(M^{-1}\sum_i q_i)^{\otimes k}$. Its expected trace distance to $m^{\otimes k}$ is at most $k\sqrt{2/M}$ by conditional independence given $B$ alone. Conditional expectation contracts the mean norm. No independence given $U^0$ has been presumed.

## 5. Initial entropy in the qubit case

For completeness use the standard spin decomposition into total spin $j$ and its multiplicity. A permutation-invariant state is a block mixture with weights $p_j$, each block maximally mixed on the multiplicity space by Schur–Weyl duality. Put $r_j=2j/M$, $\mathbf v=(\langle a\rangle_r)_{a=X,Y,Z}$. Then
$$
 \mathbb E_p(r_j^2+2r_j/M)=
 M^{-2}\sum_a\langle S_a^2\rangle_{\Gamma_0}\longrightarrow |\mathbf v|^2,
 \qquad \mathbb E_p r_j\ge M^{-1}|\langle\mathbf S\rangle_{\Gamma_0}|\to|\mathbf v|.
$$
The limit uses only two-site convergence. A spin-$j$ block has maximum mean spin length $2j$. Thus $r_j\to|\mathbf v|$ in mean square. Writing $n=M/2-j$, the multiplicity is $\binom M n-\binom M{n-1}\ge\binom M n/(M+1)$, by subtracting consecutive magnetic weight counts. Its log divided by $M$ is at least the binary entropy of $n/M$ minus $2\log(M+1)/M$ by the elementary binomial type bound. Averaging gives $\liminf S(\Gamma_0)/M\ge S(r)$. Finally $-\operatorname{tr}\Gamma_0\log(r^{\otimes M})/M\to S(r)$ by faithfulness and one-site convergence. This proves the stated vanishing of $D_0/M$.
