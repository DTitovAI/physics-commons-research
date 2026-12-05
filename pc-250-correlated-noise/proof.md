# A one-way BB84 lower bound from correlated trusted preprocessing

Denis Titov (DTitovAI), independent researcher, with OpenAI Codex (GPT-6).

**Theorem submitted for review.** For ideal single-qubit BB84 with equal bit and phase error probabilities $q$, there is a positive asymptotic secret-key rate using forward classical postprocessing at every
$$0\le q<q_{\rm G}=\frac{2-\sqrt{3}}2=0.13397459621556\ldots.$$
The construction fixes finite block sizes at each strict subthreshold point. It establishes achievability. The exact one-way threshold, its endpoint, a practically useful rate near this bound and finite-key performance remain open.

## The raw source and a forward protocol

We use asymptotic, authenticated BB84 with ideal qubit signals, random permutation/sampling and the usual Bell-diagonal collective-state reduction. For each fixed finite preprocessing block, the standard permutation-symmetric reduction to collective attacks gives the same asymptotic achievable rate. The block sizes below are fixed before the number of independently processed key blocks tends to infinity. Error probabilities can be enlarged slightly within a strict margin in conducting parameter estimation. [Kraus, Gisin and Renner](https://arxiv.org/abs/quant-ph/0410215) · [Christandl, König and Renner](https://arxiv.org/abs/0809.3019) · [Smith, Renes and Smolin](https://arxiv.org/abs/quant-ph/0607018)

Write $a=1-2q$ and $b=2\sqrt{q(1-q)}$, so $a^2+b^2=1$. We first take $0<q<1/2$. For independent bit and phase errors, Bob observes Alice's uniform raw bit $X$ through a binary symmetric channel of crossover $q$. Eve's informative state is $|\psi_x\rangle=\sqrt{1-q}|0\rangle+(-1)^x\sqrt{q}|1\rangle$. The bit-error flag is independent in this case.

For completeness, suppose the two Pauli errors have an arbitrary joint law $p(d,z)$ with the same observed marginals. Given $X=x$, Eve's marginal is a direct sum over bit-error flags $d$ of pure phase states with unnormalized amplitudes $(-1)^{xz}\sqrt{p(d,z)}$. From $|\psi_x\rangle$ she can create this ensemble by the diagonal instrument $K_d=\sum_z\sqrt{p(d\mid z)}|z\rangle\langle z|$, retaining $d$ as a classical flag. Its operators satisfy $\sum_d K_d^* K_d=I$. Thus the independent-error phase output simulates every allowed Eve marginal, including after data-dependent public masks via the same instrument on each bit. Bob's marginal only uses the bit-error probability. The achievable entropy difference depends on these two marginals separately. This degradation proves the worst-case property for the correlated randomization used below. If the measured error rates are upper bounds, the worst bit channel follows by adding classical noise. The purer phase ensemble at the *larger* permitted phase-error rate can simulate the smaller one: the larger-rate pair has a smaller positive overlap $1-2q$ and can be isometrically mapped to the desired pair tensored with auxiliary vectors whose overlap supplies the ratio. [Kern and Renes](https://arxiv.org/abs/0712.1494)

Let $U=\pm1$ be a fair private logical bit chosen by Alice. Conditional on $U$, draw a private real variable $s$ from a law $\pi_U$ with $\pi_-$ the reflection of $\pi_+$. On an inner block of $m$ raw bits generate independent codeword signs conditional on $s$, each with mean $s/\sqrt m$; the prior has bounded support $|s|<\sqrt m$. Interpret a positive sign as bit zero. Announce the word $M=X^m\oplus C$ where $C$ is the generated binary word. Because $X^m$ is uniform and independent of $C,U$, the public word is independent of both. Adding $M$ to Bob's raw observations reveals a noisy copy of $C$. Conditional on $M$, conjugating Eve's $i$th qubit by $Z^{M_i}$ gives the phase output for $C_i$. This reversible correction accounts for all bits of the public message.

Bob's inner-block distributions $B_U$ are mixtures of $m$ independent signs of mean $as/\sqrt m$. Eve's conditional states are
$$E_U=\int \rho_{s/\sqrt m}^{\otimes m}\,d\pi_U(s),\qquad
\rho_t=\tfrac12(I+aZ+btX).$$
They obey $E_-=Z^{\otimes m}E_+Z^{\otimes m}$. Alice may repeat this encoder on $n$ fresh inner blocks for the same $U$, drawing each private latent independently conditional on $U$. New logical bits use fresh raw bits. Every classical message goes from Alice to Bob. Devetak–Winter gives achievable rate $[H(U\mid E^n)-H(U\mid B^n)]/(mn)$ bits per sifted raw bit whenever the numerator is positive. [Devetak and Winter](https://arxiv.org/abs/quant-ph/0306078)

## An affinity test with a finite outer block

Define $C_B=\sum_y\sqrt{B_+(y)B_-(y)}$ and $C_E=\operatorname{Tr}\sqrt{E_+}\sqrt{E_-}$. The latter is the trace of the product of the positive square roots. We show that $C_E>C_B$ suffices and give a finite error bound for numerical witnesses. In the present protocol the states have full rank.

Let $A$ and $JAJ$ be two density matrices interchanged by a self-adjoint unitary $J$, with equal priors. Write $\lambda_i,|i\rangle$ for the eigenpairs of $A$, $C=\operatorname{Tr}\sqrt A\sqrt{JAJ}$, and sample $(i,j)$ with probability $C^{-1}\sqrt{\lambda_i\lambda_j}|\langle i|J| j\rangle|^2$. The random variable $L=\ln\lambda_i-\ln\lambda_j$ has a symmetric law. We have $\mathbb E\cosh(L/2)=1/C$ by summing the squared entries of the unitary. Hence its variance satisfies $\sigma^2\le 8(C^{-1}-1)$.

For $n$ copies let $P_E(n)$ be the optimal error. Expand the overlap of the two product eigenbases by inserting the two orthogonal projectors of the optimal test. The squared absolute value of their sum is at most twice the sum of their squared absolute values. Multiply by the minimum of the two product eigenvalues. Bound the minimum by the first eigenvalue on the projector for guessing the second state, and by the second eigenvalue on the complementary projector. Summing the basis indices then gives
$$4P_E(n)\ \ge\sum_{\mathbf i,\mathbf j}\min(\lambda_{\mathbf i},\lambda_{\mathbf j})|\langle\mathbf i| J^{\otimes n}|\mathbf j\rangle|^2
=C^n\,\mathbb E\exp[-|L_1+\cdots+L_n|/2].$$

For $n=2k$, the sum has the same law as the difference of two independent $k$-sums. Each $k$-sum lies in $[-2\sigma\sqrt k,2\sigma\sqrt k]$ with probability at least $3/4$. Cover that interval by at most $1+2\sigma\sqrt k$ bins of length at most two. The probability that both sums lie in the same bin is at least $(3/4)^2/(1+2\sigma\sqrt k)$ by Cauchy–Schwarz. If $\sigma=0$, take one bin. On that event the exponential is at least $e^{-1}$. Consequently
$$P_E(n)\ge\frac{9 C_E^n}{64e[1+4\sqrt{n(C_E^{-1}-1)}]}.$$
For Bob, likelihood testing gives $P_B(n)\le C_B^n/2$. The min-entropy guessing identity yields $H(U\mid E^n)\ge -\log_2(1-P_E)\ge P_E/\ln2$. Binary Fano and $h_2(x)\le x(1-\ln x)/\ln2$ give $H(U\mid B^n)\le C_B^n(1+\ln2-n\ln C_B)/(2\ln2)$. Thus strict $C_E>C_B$ implies positive one-way rate for all sufficiently large even $n$. The finite bound is convenient for reproducing explicit outer lengths; the same strict implication also follows from the quantum Chernoff theorem. [König, Renner and Schaffner](https://arxiv.org/abs/0807.1338) · [Audenaert et al.](https://arxiv.org/abs/quant-ph/0610027) · [Nussbaum and Szkoła](https://arxiv.org/abs/quant-ph/0607216)

## The limiting inner channel

Fix a bounded interval for $s$. Bob's sufficient Hamming statistic can be written as the sum of the received signs divided by $\sqrt m$. Conditional on $s$, it converges in distribution to $N(as,1)$ by the bounded triangular-array central limit theorem. This gives convergence of any fixed finite binning whose boundaries have zero Gaussian probability, also after averaging over $s$.

For Eve, the qubit family's Bloch vector is $(bs/\sqrt m,0,a)$. Up to vanishing trace-norm error on the product state, it is the fixed-spectrum state with Bloch length $a$ rotated by angle $bs/(a\sqrt m)$ around the $y$-axis. Indeed, the two one-copy matrices differ by $O(m^{-1})$ uniformly on each bounded $s$-interval. Their smallest eigenvalues are bounded away from zero there for large $m$. The one-copy relative entropy is $O(m^{-2})$ by the second-order expansion about equal faithful states, uniformly on this compact neighborhood. Additivity and Pinsker's inequality give product trace-norm discrepancy $O(m^{-1/2})$.

Apply Theorem 1.1 of Guţă and Kahn with central eigenvalue $1-q$, rotation parameters $(0,-bs/(2a))$, and quadratures $[Q,P]=i$ with vacuum variance $1/2$. Their formula (1.2) gives a displaced thermal state with means $(\kappa s,0)$, covariance $V_0 I$, and
$$V_0=\frac1{2a},\qquad \kappa=\frac{b}{\sqrt{2a}}.$$
Specifically the thermal ratio is $q/(1-q)$, and the coherent displacement is $bs/(2\sqrt a)$. The paper provides channels in *both* directions with trace-norm errors tending uniformly to zero on bounded local intervals. [Guţă and Kahn, Eqs. (1.1)–(1.4)](https://arxiv.org/abs/quant-ph/0512075)

For a prior on a bounded interval the same comparison holds after mixing by linearity and the trace triangle inequality. To see the direction needed here, send the two oscillator mixtures through the channel back to $m$ qubits. The Petz affinity $\operatorname{Tr}\sqrt\rho\sqrt\sigma$ increases under trace-preserving quantum channels. This is the data-processing inequality for Petz Rényi order $1/2$, or follows from joint concavity and Stinespring dilation. Trace-norm perturbations change the affinity by at most $\sqrt{\|\rho-\rho'\|_1}+\sqrt{\|\sigma-\sigma'\|_1}$ by the Powers–Størmer inequality and Hilbert–Schmidt Cauchy–Schwarz. It follows that $\liminf_m C_E(m)$ is at least the oscillator affinity. A finite-dimensional approximation by trace-norm truncation gives the same data-processing argument for the oscillator. For Bob, binning increases classical affinity. Refine finite binnings of the limit distributions (including the tail bins) to approach the density affinity. Then $\limsup_m C_B(m)$ is at most the Gaussian-mixture affinity. These one-sided limits are sufficient. [Petz](https://doi.org/10.1016/0034-4877(86)90067-4) · [Powers and Størmer](https://doi.org/10.1007/BF01645492)

The accompanying explicit reverse-channel error estimate and finite classical binning also prove this implication constructively, with specified dimensions at representative rates. [Finite Gaussian transfer proof](finite-gaussian-proof.md)

## The Gaussian inequality

Write $\pi_\pm=N(\pm\mu,v)$ with $\mu>0$, $v>0$, temporarily without the support cutoff. Bob's two Gaussian laws have means $\pm a\mu$ and variance $1+a^2v$. Their affinity is
$$C_B^{\rm G}=\exp[-\mu^2/(2(v+a^{-2}))].$$
Eve's mixtures are Gaussian states with opposite position means $\pm\kappa\mu$ and the same covariance $\operatorname{diag}(V,V_0)$ for $V=V_0+\kappa^2v$.

For a single-mode Gaussian state of symplectic eigenvalue $\nu=\sqrt{VV_0}$, its normalized positive square root is a Gaussian state with the same mean and covariance multiplied by $d=1+\sqrt{1-1/(4\nu^2)}$. This follows by replacing the geometric thermal ratio $(2\nu-1)/(2\nu+1)$ by its square root in the thermal eigenbasis, then applying the same squeezing and displacement. The Hilbert–Schmidt overlap of two such equal-covariance Gaussian states divided by its value at coincident means is $\exp[-(2\kappa\mu)^2/(4Vd)]$, by integrating their two Gaussian Wigner functions. Restoring the trace factors of the square roots makes the coincident value one. Thus
$$C_E^{\rm G}=\exp[-\mu^2/(2N_E(v))],\qquad N_E(v)=\frac{V}{2\kappa^2}\left(1+\sqrt{1-\frac{1}{4VV_0}}\right).$$
These formulas also follow from the equal-temperature Gaussian Chernoff calculation. [Calsamiglia et al.](https://arxiv.org/abs/0708.2343)

Rationalizing the square root gives
$$N_E(v)-v=\frac1{b^2}-\frac{a^2}{2b^2\left(1+\sqrt{1-a^2/(1+b^2v)}\right)}.$$
The right side increases with $v$ to $(1-a^2/4)/b^2$. Thus for some fixed finite $v$ we have $C_E^{\rm G}>C_B^{\rm G}$ whenever
$$a^2(1-a^2/4)>b^2=1-a^2.$$
In $0<a<1$ this is exactly $a>\sqrt3-1$, or $q<(2-\sqrt3)/2$.

For each such $q$ choose one finite $v$ satisfying the strict comparison. Condition the two reflected priors on $[-T,T]$ and take $T$ finite and sufficiently large. Classical total variation and quantum trace-norm errors are bounded by the removed tail mass and twice that mass, respectively. The strict comparison therefore persists. Fix this cutoff. The preceding local comparisons now apply, so a fixed finite $m>T^2$ also has $C_E>C_B$. One can discretize the fixed bounded prior to finite precision since, at fixed $m$, the output laws depend continuously on it and the advantage is strict. Fix a sufficiently large even outer length $n$ as above before applying asymptotic key distillation. This order of choices needs no uniform-rate assertion at $q=q_{\rm G}$. At $q=0$ the raw bits already yield key.

## Sharpness for the single-mode Gaussian affinity test

For this particular limiting test the boundary is exact, even if the two Gaussian input laws are allowed independent means and variances. Let the two latent laws be $N(\mu_i,v_i)$ with $v_i\ge0$ and put $V_i=V_0+\kappa^2v_i$, $d_i=1+\sqrt{1-1/(4V_iV_0)}$. For this pair the quantum affinity equals the classical probability affinity of two **two-dimensional** normal laws with means $(\mu_i,0)$ and diagonal covariances
$$\operatorname{diag}\big(N_E(v_i),\,d_iV_0/2\big).$$
Indeed the Wigner functions of the positive square roots of the two output states are positive Gaussians of covariances $\operatorname{diag}(d_iV_i,d_iV_0)$. Normalize their squares to probability densities and rescale position by $1/\kappa$. The Hilbert–Schmidt overlap of the two square roots is precisely the Hellinger affinity of these densities, since each square root has Hilbert–Schmidt norm one. Squaring each Gaussian density halves its covariance. This is a calculation of overlaps; it does not presume a simultaneous physical measurement of position and momentum. [Gaussian overlap formula](https://arxiv.org/abs/0708.2343)

Write $S(v)=v+a^{-2}$ for Bob's rescaled variance. If $q\ge q_{\rm G}$ and $q<1/2$, the offset $N_E(v)-v$ is increasing and bounded above by $a^{-2}$. Consequently $N_E(v)\le S(v)$ and, for $v_2\ge v_1$, $N_E(v_2)-N_E(v_1)\ge v_2-v_1$, giving $N_E(v_2)/N_E(v_1)\ge S(v_2)/S(v_1)$. In the classical Gaussian affinity the variance factor $[2\sqrt{r}/(1+r)]^{1/2}$ decreases for variance ratio $r\ge1$. Its mean factor $\exp[-(\mu_1-\mu_2)^2/(4(S_1+S_2))]$ increases with the sum of the variances. Both comparisons show that the position-coordinate affinity is at most Bob's. The momentum-coordinate factor lies in $[0,1]$. This proves $C_E\le C_B$ for every such pair, also after tensoring independent Gaussian modes with arbitrary per-mode means and variances. Paired modes with the two hypotheses swapped are included.

Below $q_{\rm G}$ the equal-variance, opposite-mean family already achieves the strict reverse inequality. For unequal bit and phase errors the identical argument gives the exact boundary $x+y-1=xy/4$ for this Gaussian affinity test. These restrictions concern the specific inner experiment and discrimination test used here. General one-way privacy amplification remains a larger optimization problem.

## How the required block sizes grow near the new boundary

Write $\delta=q_{\rm G}-q>0$ and $\ell=\log(1/\delta)$. There are constants $C,\delta_0>0$ such that for each $0<\delta<\delta_0$ a protocol can use
$$m\le C\delta^{-12}\ell^3,\qquad n\le C\delta^{-2}\ell,$$
and achieve at least $\exp[-C\delta^{-2}\ell]$ secret bits per sifted raw bit in the asymptotic coding limit. The constants in this statement are uniform near the boundary. This gives a resource estimate for the construction. It makes no assertion of optimal scaling.

To see this, let $s_v=\sqrt{1-a^2/(1+b^2v)}$. The exact deficit from the limiting Gaussian noise offset is
$$\frac{1-a^2/4}{b^2}-[N_E(v)-v]
=\frac{a^4}{4b^2(1+b^2v)(1+s_v)^2}.$$
The limiting advantage $(1-a^2/4)/b^2-1/a^2$ has a simple zero at $q=q_{\rm G}$, with a positive linear term in $\delta$. Take $v=K/\delta$ with a sufficiently large fixed $K$, and $\mu=\sqrt v$. Then $N_E(v)-(v+a^{-2})\ge c_1\delta$ for a constant $c_1>0$. Differentiating $\exp[-v/(2N)]$ for $N=v+O(1)$ shows that $C_E^{\rm G}-C_B^{\rm G}\ge c_2\delta^2$. Both affinities tend to $e^{-1/2}$.

Use the finite inequalities in the [transfer proof](finite-gaussian-proof.md). Take integer $T,R$ of order $\sqrt{v\ell}$ with large enough constant factors that both normal tail estimates are $O(\delta^{12})$. Take $J$ of order $\delta^{-2}\sqrt\ell$ with a sufficiently large constant factor to make the binning inflation smaller than $c_2\delta^2/8$. Take the least even power of two $m$ above $\delta^{-12}\ell^3$. Uniformly in this range of $q$, the oscillator error is $O((1+T^3)/\sqrt m+(1+T^4)/m)$ and the binned classical $L^1$ discrepancy is $O(J/\sqrt m + JT^2/m+\delta^{12})$. Their square roots are $o(\delta^2)$. The stated input rounding is included at these orders. Thus the finite certified inner advantage is at least $c_3\delta^2$. Its upper Bob and lower Eve affinity bounds both remain in a fixed compact subinterval of $(0,1)$.

Finally take an even $n$ of order $K'\delta^{-2}\ell$. The outer entropy comparison has an exponential advantage $\exp[n\log(C_E/C_B)]$ over factors bounded by a constant times $(1+\sqrt n)(1+n)$. Choose $K'$ sufficiently large that the certified lower bound on Eve's conditional entropy exceeds twice the upper bound on Bob's. The former is at least $c_4^n/\operatorname{poly}(n)$ for a fixed $0<c_4<1$. Dividing the resulting positive entropy difference by $mn$ proves the stated lower bound on the rate.

## Unequal bit and phase errors

For bit error $e_b$ and phase error $e_p$ strictly between zero and $1/2$, put $x=(1-2e_b)^2$ and $y=(1-2e_p)^2$. The same preprocessing has positive one-way key whenever
$$x+y-1>xy/4.$$
Indeed Bob's inverse information in the limiting comparison becomes $1/x$. The parameter $a$ in Eve's qubit, oscillator and thermal formulas becomes $1-2e_p$, so the limiting value of $N_E(v)-v$ is $(1-y/4)/(1-y)$. Their strict comparison is the displayed symmetric inequality. The diagonal instrument proof uses only the two separate marginals. A strict inequality includes a neighborhood in the two observed error rates, which permits fixed finite parameter-estimation slack. The symmetric theorem is the diagonal $x=y$.

For comparison, on this same error plane the independent Pauli source gives an elementary converse whenever $x+y\le1$. Measuring Eve’s phase qubit in the $X$ basis gives a classical sign of conditional mean $\pm\sqrt{1-y}$. If $\sqrt{1-y}\ge\sqrt x$, independent local noise on that sign exactly reproduces Bob’s binary symmetric channel. Eve can simulate his decoding from her outputs and the forward public messages. On the symmetric line this gives the familiar upper bound $(1-1/\sqrt2)/2=0.1464466094\ldots$. The strip $1<x+y\le1+xy/4$ is left open by these arguments. [Kraus, Gisin and Renner](https://arxiv.org/abs/quant-ph/0410215) · [Tikku, Berta and Renes](https://arxiv.org/abs/2002.06580)

The codewords themselves also define stochastic inputs to the binary wiretap channel of Tikku, Berta and Renes. Its unassisted private classical capacity is positive on the achievable region, by wiretap coding for the induced binary ensemble. In the BB84 source formulation, the forward mask implements this same ensemble from a sifted uniform raw key.

## Prior work and scope

Tikku, Berta and Renes studied nonadditivity for the same binary symmetric / binary pure-state wiretap model. Hayashi and Salek explicitly allow correlated noise and translated input distributions over arbitrary finite blocks. Their Section VII numerically compares three- and four-use encoders on the symmetric line for crossover probabilities from 0.121 through 0.125. The masking construction above fits this general covariant framework. Our contribution is the particular shared-bias scaling, the proved achievable error curve, and explicit finite certificates. [Tikku, Berta and Renes](https://arxiv.org/abs/2002.06580) · [Hayashi and Salek, Sections IV and VII](https://arxiv.org/html/2610.03580v1)

Smith, Renes and Smolin introduced trusted noise and repetition in BB84. Kern and Renes studied concatenated noisy repetition and the increase in tolerated errors with block length. The previous Physics Commons result gave the cubic threshold $0.13115101070766\ldots$ for one layer. The construction here uses one *shared random bias per inner block*, a different bias for each repeated block conditional on the common logical bit, and an outer binary discrimination code. The quantum local asymptotic normality and Gaussian affinity theorems are cited ingredients. The threshold concerns ideal BB84 with forward communication; it is not a threshold for a finite experiment. The public project checker accepts a 2,000-bit single noisy repetition, iterated repetitions of total length at most nine, or a general explicitly tabulated channel up to six input bits. The earlier official score pertains to the checker-supported protocol at $q=0.13005$. The correlated protocol and its analytic threshold are offered for mathematical review. [Smith, Renes and Smolin](https://arxiv.org/abs/quant-ph/0607018) · [Kern and Renes](https://arxiv.org/abs/0712.1494) · [Earlier issue and project verdict](https://github.com/OpenRSI-Foundation/physics-commons/issues/228#issuecomment-7426500759)
