# A covariance criterion for losing all non-Gaussian input dependence under continuous monitoring

Denis Titov · Independent researcher · [PC-2572](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2572)

## 1. Statement

Consider $n<\infty$ bosonic modes. Set $\hbar=1$, let $x=(q_1,p_1,\ldots,q_n,p_n)^T$ and $[x_j,x_k]=i\Omega_{jk}$ with $\Omega$ the standard block symplectic matrix. Covariances are symmetrized, with vacuum covariance $I/2$. Write $T(\rho,\sigma)=\frac12\|\rho-\sigma\|_1$ and $d(\rho)=\inf_{\sigma\ {\rm Gaussian}}T(\rho,\sigma)$. Gaussian states may be mixed.

We use the usual continuous diffusive instrument for a linear system, with deterministic coefficients. The Hamiltonian is at most quadratic, the Markov couplings and measured system amplitudes linear, and the input fields Gaussian and initially independent of the system. Fixed inefficient or partial monitoring and no monitoring are allowed. We take the usual normal, causal, trace-preserving-on-average instrument on the full measurement record, with well-defined finite-time Gaussian evolution. Equivalently, the following are the instrument properties used in the proof.

* Events of the record up to $t$ give normal completely positive operations, countably additive on the record, consistent in trace over time. An inert reference can be adjoined by applying the identity to it. The record filtration is taken with its usual right-continuous augmentation.
* Joint Gaussian inputs, including those entangled with an inert reference, give Gaussian conditional states with deterministic continuous covariance, finite at finite times, and continuous conditional means. The covariance rule for the linear diffusion is specified in Section 2.

These properties allow the use of the instrument definition of conditioning even for inputs outside the domain of the unbounded generator. We make no assertion about a nonlinear feedback law that changes the covariance dynamics in response to the record.

Fix $s>1/2$. Use as a probe the product thermal state $\tau_s$ with covariance $sI$, purified on $n$ additional inert modes in the number basis. Denote by $Q$ its record law and by
$$
\Gamma_t=\begin{pmatrix} V_t&K_t\\ K_t^T&R_t\end{pmatrix}
\tag{1}
$$
the covariance after conditioning this joint experiment. The system marginal, with its actual record-dependent mean, is denoted by $G_t(Y)$. It is just the Gaussian filter initialized at $\tau_s$ and run on the supplied record $Y$. Define the deterministic number
$$
\ell_s(t)=\|V_t^{-1/2}K_t\|_{\rm F}.
\tag{2}
$$
The finite-time system covariance is strictly positive by the canonical uncertainty relation.

**Theorem 1.** The following are equivalent.

1. $\ell_s(t)\to0$.
2. For every initial density operator $\rho$, the posterior $\rho_t(Y)$ satisfies $T(\rho_t(Y),G_t(Y))\to0$ almost surely under its own record law and in mean.
3. For every initial density operator of finite mean total occupation, $\mathbb E_\rho d(\rho_t)\to0$.

Consequently the vanishing test is independent of the choice of $s>1/2$. If it fails, one fixed input with exponentially decreasing occupation tails stays a positive distance from the Gaussian set along a deterministic subsequence, with probability one. The Gaussian comparison in part 2 is evaluated on the **same** record. It need not have a limiting mean.

**Theorem 2.** For constant coefficients it suffices that the filtering Riccati equation have a positive semidefinite stabilizing solution, in the precise sense of Section 6. This covers unstable unconditional drifts. For an input of finite mean total occupation $E$ we obtain, for every $a>0$ for which the stable error flow is $O(e^{-at})$,
$$
\mathbb E_\rho d(\rho_t) \le C_a(1+\sqrt E)\exp\{-at/(2n+4)\}.
\tag{3}
$$
Section 8 improves (3) to order $e^{-at}$ and proves a matching upper and lower scale for the error of one fixed filter in terms of (2). Section 7 shows why positive diffusion by itself does not suffice even with a nonzero observation.

The general reduction question is posed in [Zhang et al., just before (2.48)](https://arxiv.org/abs/1407.8536). The distinction here is between a stabilizing filter and mere presence of noise. We give an affirmative answer with the former hypothesis, and a test for the property even when that hypothesis is unavailable.

## 2. Computing the test

Write $A,D$ for the unconditional drift and diffusion, $C$ for the observation matrix in white-noise units, $B$ for the system–observation noise cross term in the Kalman gain, with observation noise covariance the identity. Thus, in our units, the Gaussian filtering rule is
$$
\dot V=AV+VA^T+D-(VC^T+B)(CV+B^T).
\tag{4}
$$
This fixes all factors in the definition of $B,C,D$. Affine known drives affect means only. See [Genoni, Lami and Serafini, conditional Gaussian dynamics](https://arxiv.org/abs/1607.02619) for the Gaussian update, allowing for their covariance normalization. One obtains the same rule by predicting the joint Gaussian quadratures and taking the covariance Schur complement of the commuting observation increments. Their variance is $I\,dt$ to first order and their cross covariance with the predicted state is $(VC^T+B)\,dt$. This uses the Gaussian rule solely on Gaussian inputs.

Adjoin an idle system with zero drift, diffusion and measurement columns. The off-diagonal and reference blocks then obey
$$
\dot K=[A-(VC^T+B)C]K,\qquad
\dot R=-K^TC^TCK,\qquad
(V_0,K_0,R_0)=(sI,\sqrt{s^2-1/4}\,Z,sI),
\tag{5}
$$
with $Z=\operatorname{diag}(1,-1,\ldots,1,-1)$. The initial data follow by purifying each geometric distribution as a two-mode squeezed state. In particular
$$
0\preceq K^TV^{-1}K\preceq R\preceq sI .
\tag{6}
$$
The first two inequalities also follow from ordinary covariance positivity. The upper bound on $R$ holds more generally by conditioning an inert reference with deterministic posterior covariance and averaging over the observations. Thus (2) can be computed from matrices of fixed size.

## 3. A Gaussian estimate uniform in the system covariance

Here is the technical point needed when the system is strongly squeezed or has arbitrarily large variance. Let $\gamma$ be a joint Gaussian with blocks $V,K,R$ satisfying (6), and let $\gamma_S,\gamma_R$ be its marginals. Then
$$
\|\gamma-\gamma_S\otimes\gamma_R\|_1
\le (1+\sqrt3)\left[\sqrt{2ns}\,\ell+s\,\ell^2\right],
\qquad \ell=\|V^{-1/2}K\|_{\rm F}.
\tag{7}
$$
No lower bound on a symplectic eigenvalue beyond physicality is needed.

Remove the means by local displacements. Interpolate from the product to the joint state by replacing $K$ with $uK$, $0\le u\le1$. Every intermediate covariance satisfies the uncertainty inequality by convexity, so it defines a centered Gaussian $\gamma_u$. Its characteristic function, evaluated on $W=\exp(i\xi^T x+i\eta^T y)$ with $y$ the reference quadratures, satisfies
$$
\partial_u\chi_u=-\xi^TK\eta\,\chi_u.
$$
Put $M=K^TV^{-1}K$. For the standard coordinate vectors $e_j$ of the reference define
$$
L_j=(V^{-1}K e_j)^T x,\quad H_j=(\Omega e_j)^T y,\quad
\mathcal A_j(T)=(L_j T+T L_j)/2,\quad
\mathcal D_j(T)=[H_j,T].
$$
The Weyl transform $\operatorname{Tr}(W\,\cdot\,)$ turns $\mathcal D_j$ into multiplication by $\eta_j$, since $[W,H_j]=\eta_jW$. For $\mathcal A_j\gamma_u$ the transform is
$i(\xi^T K e_j+u\eta^T M e_j)\chi_u$ by differentiating the Weyl characteristic function with symmetric ordering. Hence the trace-class operator
$$
J_u=i\sum_j\mathcal D_j\mathcal A_j(\gamma_u)
       +u\sum_{jk}M_{jk}\mathcal D_j\mathcal D_k(\gamma_u)
\tag{8}
$$
has transform $\partial_u\chi_u$. The second term cancels the unwanted reference quadratic.

For the norm estimate, $\langle L_j^2\rangle=M_{jj}$, $\langle H_j^2\rangle\le s$. Each centered Gaussian quadrature has fourth moment three times its variance squared. The two quadratures on opposite systems commute. Thus
$$
\|H_j L_j\gamma_u\|_1\le\sqrt{\langle L_j^2 H_j^2\rangle}
 \le\sqrt{3sM_{jj}},\quad
\|H_j\gamma_u L_j\|_1\le\sqrt{s M_{jj}}.
$$
Both use Hilbert–Schmidt Cauchy–Schwarz after inserting two square roots of the state, as do the adjoint bounds. They justify the unbounded products as trace-class extensions. Therefore the first sum has norm at most $(1+\sqrt3)\sqrt{2ns}\,\ell$. Diagonalize $M$ in the second sum. For each real unit eigenvector $v$, $H(v)=\sum v_jH_j$ has variance at most $s$ and
$\|[H(v),[H(v),\gamma_u]]\|_1\le 2(1+\sqrt3)s$ by the same bounds. The eigenvalues sum to $\ell^2$. Integrating the factor $u$ gives (7).

For rigor in the differentiation argument, test (8) against any finite matrix in the oscillator number basis. Its Weyl transform is a polynomial times a decaying Gaussian. Weyl Fourier inversion, or direct Fourier inversion of the position kernels, allows scalar differentiation and integration under this test. The resulting pairing with $\gamma_1-\gamma_0$ equals the integral of the pairing with $J_u$. The moment bounds above are uniform in $u$. Taking the supremum over finite number-basis matrices of operator norm at most one gives the trace norm by finite-rank compression. Thus no assumption of differentiability of eigenvectors at a pure Gaussian endpoint enters (7).

## 4. From a thermal probe to every input

Let $\tau=\tau_s$ and $|\Psi\rangle=\sum_j\sqrt{\tau_j}|j\rangle_S|j\rangle_R$, in multi-index number notation. Write $\gamma_t(Y)$ for its normalized joint posterior under $Q$. For any positive trace-class input $A$ write $U_t(A)$ for the unnormalized system output as an operator density with respect to $Q$ on the record up to $t$. Its trace $Z_t(A)$ is the record likelihood, of mean $\operatorname{Tr}A$. When this is nonzero the posterior is $U_t(A)/Z_t(A)$. All full-path record laws are absolutely continuous with respect to $Q$. Indeed a record event has a positive input effect, and if its expectation against the faithful $\tau$ is zero the effect vanishes. Equivalently, this follows first for inputs dominated by a multiple of $\tau$ and then by trace-norm approximation, since the bound on the probability difference extends from finite-time events to their generated sigma algebra. Each $Z_t(A)$ is consequently a uniformly integrable martingale under $Q$, converging to the full-path density.

For $A=\sqrt{\tau} F^T\sqrt{\tau}$ with bounded $F\ge0$ on the reference, application of the instrument on just the system gives
$$
U_t(A)=\operatorname{Tr}_R[(I\otimes F)\gamma_t],\quad
Z_t(A)=\operatorname{Tr}[F\gamma_{R,t}].
\tag{9}
$$
This is the purification identity, with transpose in the purifying basis. It only represents different input laws. It requires no physical operation on the unknown input. Define $b_s(t)$ as the right side of (7). By duality with bounded system tests,
$$
\|U_t(A)-Z_t(A)G_t\|_1\le \|F\| b_s(t).
\tag{10}
$$
Every positive input supported on finitely many total occupation levels has this representation with bounded $F$. It follows from (10) that $\ell_s(t)\to0$ implies the claim for such inputs, since the limiting density is strictly positive almost surely under the corresponding input law.

Here are the approximation and continuous-time details for a general density operator $\rho$. For positive finite-level compressions $A_m$ tending to $\rho$ put $D_m=|\rho-A_m|$. By positivity of the instrument,
$$
\|U_t(\rho)-Z_t(\rho)G_t\|_1
\le 2 Z_t(D_m)+\|F_m\| b_s(t).
\tag{11}
$$
Indeed a self-adjoint difference has positive and negative parts with sum $D_m$. For the mean, integrate (11) under $Q$, divide by two, let $t$ grow and then let $m$ grow. For almost-sure convergence take a subsequence with $\operatorname{Tr}D_m\le 2^{-2m}$ after relabeling. The probability under $Q$ that $\sup_t Z_t(D_m)>2^{-m}$ is at most $2^{-m}$ by the nonnegative martingale maximal inequality. Thus the first term can be made uniformly small almost surely. Take a limsup in (11) for each fixed $m$ and finally divide by $Z_t(\rho)$, which tends to a strictly positive value under the true law.

To pin down versions, first apply all bounds on the nonnegative rationals. Gaussian paths with continuous parameters are trace-norm continuous locally in time. For instance the Weyl test on finite number matrices gives entrywise continuity, and on compact time intervals the bounded pathwise second moments give uniformly small occupation tails. Equation (9) gives continuous versions for the finite-level outputs. The maximal argument gives uniform convergence of those outputs on rational times to $U_t(\rho)$ along the chosen subsequence, since their difference from it is bounded by $Z_t(D_m)$. They therefore extend to a continuous limit on compact intervals. At every fixed real time the same limit represents the instrument output by the $L^1(Q)$ compression error bound. Use these versions throughout. The likelihood trace is a nonnegative continuous martingale, so under the true law it does not hit zero (zero is absorbing under $Q$). This proves part 2 of Theorem 1, and part 3 follows because $G_t$ is Gaussian.

## 5. Why the test is necessary

Suppose $\ell_s(t)$ does not tend to zero. Along some deterministic sequence $t_i\to\infty$ a single reference coordinate $e_j$ satisfies
$$
c_i=\|V_{t_i}^{-1/2}K_{t_i}e_j\|\ge c_0>0.
$$
This uses finitely many columns. By (6), $c_i^2\le r_i=(R_{t_i})_{jj}\le s$. Choose the **one fixed input**
$$
\rho=\sqrt{\tau}F^T\sqrt{\tau}/\operatorname{Tr}(\tau F^T),
\quad F=I+\tfrac12\cos(y_j),\quad y_j=e_j^T y .
\tag{12}
$$
It is dominated by $3\tau$ and hence has exponential occupation tails. For each of the selected times use the output quadrature with coefficient $v_i=V_{t_i}^{-1}K_{t_i} e_j/c_i$, centered at the probe mean. The probe law of its value $z$ has variance one, and its covariance with $y_j$ is $c_i$. These two measurements commute. Given the record their joint law under the Gaussian probe is a classical bivariate normal. With $\theta$ the conditional reference mean modulo $2\pi$, (9) gives the following density for the output quadrature under (12), writing $\phi$ for the standard normal density:
$$
\phi(z)\,
\frac{1+\tfrac12 e^{-(r_i-c_i^2)/2}\cos(\theta+c_i z)}
     {1+\tfrac12 e^{-r_i/2}\cos\theta}.
\tag{13}
$$
The phase may depend on both time and record. The denominator is at least $1/2$.

This family stays a strictly positive TV distance from **all** real Gaussian distributions. The parameters $c_0\le c\le\sqrt{s}$, $c^2\le r\le s$, $\theta$ on the circle form a compact set. The map to densities is continuous in $L^1$ by domination. The ratio to $\phi$ is bounded above and away from zero and is nonconstant. A normal density with both bounds on this ratio would have to equal $\phi$, by taking its log ratio. Finally normal laws are closed among densities for TV convergence. Tightness bounds their means and variances above in absolute size, and a subsequence of variances tending to zero would give a point mass as weak limit. Compactness now gives the uniform positive separation. The same argument handles any degenerate comparison law.

Every Gaussian system state yields a normal quadrature law. Trace distance bounds the distance of the observed laws, even though the comparison quadrature is selected at each time and centered using the record. Thus (13) lower bounds $d(\rho_{t_i})$ uniformly, almost surely at all selected times. This contradicts part 3 and proves necessity. It also explains the normalization in (2). The detector tests an output measured in units of its current standard deviation.

## 6. Stabilizing Riccati solutions and a finite-energy rate

Assume now that all matrices are constant and there is a real symmetric $P\succeq0$ solving (4) with zero left side and
$$
F_*=A-(PC^T+B)C\quad\text{Hurwitz}.
\tag{14}
$$
One can test (14) directly on the finite matrices. In conventions with noise correlations one must include the cross term $B$ in this test. We use existence of the stabilizing solution itself. No assertion that detectability by itself suffices for an arbitrary choice of noise matrices is needed.

Take $s\ge s_0>2\|P\|+1$, set $D_0=sI-P$, $E_t=e^{F_* t}$ and
$$
J_t=\int_0^t E_v^T C^T C E_v\,dv,\qquad
X_t=E_t(I+D_0J_t)^{-1}.
$$
Direct differentiation gives
$$
V_t=P+E_t(D_0^{-1}+J_t)^{-1}E_t^T,\qquad K_t=X_t K_0.
\tag{15}
$$
Indeed $U=V-P$ satisfies $\dot U=F_* U+UF_*^T-UC^TCU$, and $\dot X=(F_*-UC^TC)X$. The inverse in $X$ has norm at most $\sqrt{\operatorname{cond}(D_0)}\le\sqrt2$ by similarity to $(I+D_0^{1/2}J_tD_0^{1/2})^{-1}$. For any $a$ as in (3) we have
$$
\|V_t\|\le\|P\|+C_a s e^{-2at},\quad
\|K_t\|_{\rm F}\le C_{a,n}s e^{-at}.
$$
For any unit real $u$ the conjugate quadrature along $-\Omega u$ has variance at most $\|V_t\|$. The uncertainty inequality gives $u^TV_tu\ge 1/(4\|V_t\|)$. Thus for fixed $s$ the test vanishes exponentially, proving the qualitative assertion without an energy restriction. The estimates are uniform for varying $s\ge s_0$ with $s e^{-2at}\le s_0+2$ and give $\ell_s(t)\le C s e^{-at}$ there.

For (3) let $A_m=\Pi_m\rho\Pi_m$ with $\Pi_m$ projecting onto total occupation at most $m$. The tail probability is at most $E/(m+1)$. Splitting $\rho-\Pi_m\rho\Pi_m$ on the two sides and using Hilbert–Schmidt Cauchy–Schwarz gives $\|\rho-A_m\|_1\le 2\sqrt{E/(m+1)}$. Use a different probe for each desired time bound, with $s=s_0+m$. On the cutoff the smallest eigenvalue of $\tau_s$ is
$$
(s+1/2)^{-n}\left(\frac{s-1/2}{s+1/2}\right)^m\ge c(n,s_0)(m+1)^{-n}.
$$
The geometric factor has a positive uniform lower bound by $\log(1+z)\le z$. Thus $\|F_m\|\le C(m+1)^n$. Taking the expectation as in (11) bounds the mean distance to the set by
$$
2\sqrt{E/(m+1)}+C(m+1)^n\big(s^{3/2} e^{-at}+s^3 e^{-2at}\big).
$$
Choose $m=\lfloor e^{at/(n+2)}\rfloor$. This satisfies the uniform variance requirement and gives (3), adjusting the constant for bounded times. The moving probe was used only for the quantitative distance to the set. The almost-sure conclusion uses a single fixed filter.

## 7. An expanding direction, with and without a useful observation

Here is a single-mode physical comparison. Use a squeezing Hamiltonian $\lambda(qp+pq)/2$ with $\lambda>0$, and two vacuum couplings $\sqrt\kappa\,q,\sqrt\kappa\,p$ with $\kappa>0$. Monitor one real output quadrature by ideal homodyne detection, leaving the other bath unobserved. In (4) we have $A=\operatorname{diag}(\lambda,-\lambda)$, $D=\kappa I$, $B=0$ and $C$ equal to $2\sqrt{\kappa}$ times the row selecting the measured coordinate. Indeed a Hermitian coupling gives $-\tfrac{\kappa}{2}[q,[q,\cdot]]$ or its $p$ counterpart and diffusion $\kappa$ in the conjugate coordinate. Its measured mean signal is twice the coupling mean. Both cases have nonsingular diffusion and the two quadratures generate an irreducible operator algebra.

* Monitor $q$. A stabilizing diagonal solution has entries $(\lambda+\sqrt{\lambda^2+4\kappa^2})/(4\kappa)$ and $\kappa/(2\lambda)$. The error drift has rates $-\sqrt{\lambda^2+4\kappa^2}$ and $-\lambda$. Both conclusions of Theorem 2 hold even though the unconditional drift is unstable.
* Monitor $p$. Starting at the diagonal thermal probe the $q$ variance is $s e^{2\lambda t}+\kappa(e^{2\lambda t}-1)/(2\lambda)$ and the $q$ reference covariance is $\sqrt{s^2-1/4}\, e^{\lambda t}$. The squared normalized cross term tends to $(s^2-1/4)/(s+\kappa/(2\lambda))>0$. The input (12) on that reference coordinate fails to Gaussianize. The expanding direction is undetected. This example is outside (14).

For another normalization check, a quantum nondemolition measurement of $q$ alone with zero Hamiltonian and coupling $\sqrt\kappa q$ has $V_q=s/(1+4\kappa s t)$, $V_p=s+\kappa t$, and diagonal $K$ with entries $\sqrt{s^2-1/4}/(1+4\kappa s t)$ and $-\sqrt{s^2-1/4}$. Both terms in (2) vanish although the raw $p$ cross covariance persists. This lies beyond the stabilizing case and illustrates why a test of $K_t$ alone is insufficient.

## 8. Sharp scale of forgetting for one fixed comparison filter

We strengthen the rate by keeping the probe fixed and controlling a weighted reference test **after integrating over the records**. The quantitative result concerns accuracy of the probe filter. It is useful even when the input is already Gaussian.

**Theorem 3.** For each fixed $s>1/2$ there is a finite $C_{n,s}$, independent of the system covariance, coefficients and time, such that
$$
\mathbb E_\rho T(\rho_t,G_t)\le C_{n,s}\sqrt{1+E}\,\ell_s(t).
\tag{16}
$$
For any fixed occupation budget $E_0>0$ there is $c(n,s,E_0)>0$ such that the supremum of the left side over inputs of mean occupation at most $E_0$ is at least $c(n,s,E_0)\ell_s(t)$. In particular (14) gives the stronger upper bound $C_{a,n,s}\sqrt{1+E}\,e^{-at}$ for a fixed $s>2\|P\|+1$. There is no matching lower claim for distance to the *set* of Gaussians. Even a fixed list of $2n$ coherent inputs witnesses the comparison lower bound, by taking the largest error in that list at each time.

### 8.1. Two trace identities

Suppress $t$. Displace only the system in the probe posterior to zero mean using the record. Keep the actual conditional mean of the reference. As in Section 3, interpolate the cross covariance by $uK$, without changing either marginal or mean. Denote the resulting states by $\gamma_u(Y)$. The reference mean is Gaussian under $Q$ with covariance $sI-R$. Indeed its mixture of Gaussian marginals with fixed covariance $R$ is exactly the original thermal reference, since the system operation is trace preserving on average. Division of their characteristic functions gives the assertion, also in the singular case. Consequently the averaged joint state $\bar\gamma_u$ is centered Gaussian with blocks $V,uK,sI$.

Put $K_0=\sqrt{s^2-1/4}\, Z$, $X=uK K_0^{-1}$ and $Y_0=V-sXX^T$. For every bounded reference effect $D\ge0$, let $A_D=\sqrt{\tau}D^T\sqrt{\tau}$. Then
$$
\operatorname{Tr}[(W_S(\xi)\otimes D)\bar\gamma_u]
=e^{-\xi^T Y_0\xi/2}\operatorname{Tr}[W_S(X^T\xi) A_D].
\tag{17}
$$
To see this first take $D$ to be a reference Weyl operator, extending the expression linearly. The original purification has blocks $sI,K_0,sI$. Testing it at $X^T\xi,\eta$ gives exactly the joint characteristic function on the left after multiplication by the scalar. Weyl uniqueness on the reference gives the assertion for every bounded test. The calculation does not require an inverse to the dynamical map.

Use $\ell=\ell_s(t)$, $M=K^T V^{-1}K$ and $L_j=l_j^Tx$ as in Section 3. If $D$ is supported on total occupations $\le m+1$, write $z_D=\operatorname{Tr}A_D$. Differentiating (17) twice in the direction $l_j$ yields
$$
\begin{split}
\int\operatorname{Tr}[(L_j^2\otimes D)\gamma_u(Y)]\,dQ
&= (l_j^TY_0l_j)z_D+\operatorname{Tr}[((X^Tl_j)^T x)^2 A_D]\\
&\le M_{jj}(1+C_{n,s}(m+2)\ell^2)z_D .
\end{split}
\tag{18}
$$
Here $l_j^TVl_j=M_{jj}$, $\|X^T l_j\|\le\|K_0^{-1}\|\ell\sqrt{M_{jj}}$ and the sum of the quadrature squares is $2\mathcal N+n$ for total number $\mathcal N$. Cauchy–Schwarz gives the bound on any linear combination. These trace identities apply to unnormalized tests as well. No norm bound on $V$ has entered.

### 8.2. Controlling the cost of the input effect

Take $A=\Pi_m\rho\Pi_m$, $F=\tau^{-1/2}A^T\tau^{-1/2}$, and $E_m=\operatorname{Tr}(\mathcal N A)\le \min(E,m)$. For any reference unit quadrature $H$,
$$
z_F\le1,\quad z_{HFH}\le C_{n,s}(1+E_m),\quad
z_{H^2 F H^2}\le C_{n,s}(m+2)(1+E_m).
\tag{19}
$$
For example $z_{HFH}=\operatorname{Tr} A^T B B^\dagger$ with $B=\tau^{-1/2}H\tau^{1/2}$, and the final quantity uses $B^2(B^\dagger)^2$. Conjugating an annihilator or creator by the thermal factors just multiplies it by the square root of the geometric occupation ratio or its reciprocal. Hence $\|B^\dagger f\|^2\le C_{n,s}\langle f,(\mathcal N+1)f\rangle$ on finite vectors. After this first application the support has occupation at most $m+1$. Applying the bound once more proves (19). All sandwiches with $F$ here are finite matrices.

Test (8) after applying the reference weight $F$, now with the system displaced as above. Formula (8) still holds in the presence of the reference mean, since its contribution to the characteristic function is a phase independent of $u$ and of the system argument. For a term $\mathcal D_j\mathcal A_j$, the trace norm after the weighted partial trace is at most
$$
\sqrt{t_F\,t^{L_j}_{H_j F H_j}}+
\sqrt{t_{H_j F H_j}\,t^{L_j}_F},\qquad
 t_D=\operatorname{Tr}[(I\otimes D)\gamma_u],\quad
 t^L_D=\operatorname{Tr}[(L^2\otimes D)\gamma_u].
\tag{20}
$$
For instance in a term $L H\gamma_u$ insert $\sqrt F$ on both sides of the reference and split $\gamma_u$ into two square roots. Hilbert–Schmidt Cauchy–Schwarz gives the first product. The terms with $H$ and $L$ on opposite sides give the second. Adjoint terms and the factor $1/2$ give (20). Partial trace is contractive in trace norm. Since $\int t_D\,dQ=z_D$, Cauchy–Schwarz on the record and (18)–(19) bound the integrated sum of (20) by
$$
C_{n,s}\ell\sqrt{1+E_m}\sqrt{1+(m+2)\ell^2}.
$$
For the double reference commutator, diagonalize $M$ as in Section 3. The weighted norm for each unit quadrature is bounded by $2\sqrt{t_F t_{H^2 F H^2}}+2t_{HFH}$ by the same splitting. Its integrated contribution including the eigenvalues is bounded by
$$
C_{n,s}\ell^2\big(\sqrt{(m+2)(1+E_m)}+1+E_m\big).
$$
These estimates are uniform along the interpolation. Integrate in $u$ using finite matrix tests as in Section 3. At the two ends the weighted system operators are just $U_t(A)$ and $Z_t(A)G_t$ up to the same unitary displacement, by (9). Thus their mean trace-norm difference under $Q$ is bounded by the last two displays. When $0<\ell\le1$, take $m=\lfloor\ell^{-2}\rfloor$, use $E_m\le m$, and add the trace-norm truncation error as in (11). This proves (16). At $\ell=0$ use exact factorization and approximation. At $\ell>1$ the distance is at most one.

### 8.3. A matching lower bound

For $u=1$, after the record-dependent displacement, the true posterior averaged under its own record law has characteristic function given by the right side of (17) with $A_D$ replaced by $\rho$. This follows for finite-level inputs by (9) and extends to every input by trace-norm approximation. The averaged, displaced probe comparison has covariance $V$ and zero mean. Use just the $2n$ coherent inputs with displacements $d_j=\sqrt{2 E_0}\, e_j$ from the vacuum. Each has mean occupation $E_0$. By (17) its averaged displaced output has mean $Xd_j$ and covariance
$$
V'=V-(s-1/2)XX^T\preceq V .
$$
In particular $V'$ is physical since it describes an actual mixture. Choose a column maximizing $r_j=\|V^{-1/2}Xd_j\|$, so
$$
r_j\ge \frac{\sqrt{2 E_0}}{\sqrt{2n}\sqrt{s^2-1/4}}\,\ell .
$$
If $r_j=0$ the desired inequality is immediate. Otherwise use the quadrature with coefficient $V^{-1}Xd_j/r_j$. For the averaged displaced comparison it is standard normal. For the actual averaged displaced state its mean is $r_j$ and its variance is at most one. Thus the positive half-line has excess probability at least $\Phi(r_j)-1/2$, where $\Phi$ denotes the standard normal distribution function. Unitary invariance, convexity and this test give
$$
\mathbb E_{\rho_j} T(\rho_{j,t},G_t)\ \ge\ \Phi(r_j)-1/2 .
\tag{21}
$$
By (6), $r_j\le \sqrt{2 E_0 s}/\sqrt{s^2-1/4}$, so the right side is bounded below by a positive constant depending only on $n,s,E_0$ times $\ell$. The choice among these fixed inputs can depend on time, as appropriate to a supremum. The separate necessity construction (12) uses a single fixed non-Gaussian input and tests distance to the entire Gaussian set.
