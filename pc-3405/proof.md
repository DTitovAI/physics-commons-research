# Closed-loop identification by weak fluorescence

**PC-3405. A constructive sufficient-conditions answer.** We specify a family with an unknown vector in both the generator and the diffusive record, construct a positive adaptive observer and stabilizing feedback, and give sharp distinctions between record laws for two probe designs in that family. The target is the dark state of a dissipative actuator. Stabilization alone is easy here. The question is how much information survives along the stabilized trajectory. We do not assert that an arbitrary quantum plant is identifiable.

## 1. Statement and experiment

Use a two-level system with $S=|0\rangle\langle1|$, $X=S+S^\dagger$, $Y_{\rm P}=i(S^\dagger-S)$, target $P_0=|0\rangle\langle0|$ and Hamiltonian $uY_{\rm P}/2$. There is a known unobserved decay channel $\sqrt{b_0}S$, $b_0>0$, and $m\ge1$ observed homodyne channels $\theta_i S$ with fixed calibrated phases and independent shot noises. The unknown real vector is in the closed ball $\Theta$ of radius $R$ with

$$
b_0<R^2<2b_0,\qquad q_\theta=\|\theta\|^2,\qquad b_\theta=b_0+q_\theta.
$$

The upper radius is a sufficient moment condition. Time is measured in fixed units so the displayed numerical frequencies and durations are dimensionless. The lower one includes two different couplings giving the same static linear response. All proofs of the positive results also work on smaller balls. The generator is
$\mathcal L_{\theta,u}\rho=-i[uY_{\rm P}/2,\rho]+b_\theta(S\rho S^\dagger-\{S^\dagger S,\rho\}/2)$.
Write $p=\rho_{11}$, $x=\operatorname{tr}(X\rho)$. With $J\rho=S\rho+\rho S^\dagger$ and observed vector $Y$,

$$
dY=\theta x\,dt+dW,\qquad d\rho=\mathcal L_{\theta,u}\rho\,dt+(J\rho-x\rho)\theta^\top dW .
$$

Use any initial density matrices for plant and observer, and a fixed initialization of the parameter rule independent of the true value. All decisions are functions of previous observations. For $j=1,2,\ldots$ take consecutive epochs of lengths $T_j=2^j$, starting at $t_1=0$. Set $a_j=2^{-\alpha j}$ with $\alpha>0$. At the epoch start choose

$$
A_j=a_j g_j,\quad
g_j=1+\widehat p(t_j)/2+\|\widehat\theta_j\|/(2R).
$$

Here the observer state is carried forward and $\widehat\theta_j$ is estimated using only completed epochs. Either use $u=A_j$ throughout the epoch (constant or DC probe), or $u=A_j\cos(\omega(t-t_j))$ (modulated probe) with $\omega=2\pi$ in the chosen time units. The same results hold for any common predictable epoch rule $1\le g_j\le2$. The rule may depend on both estimates. It must be the **same functional of the record** under competing parameters.

Define $S_k(n)=\sum_{j\le n} T_j a_j^k$. Define the static and complex responses

$$
h(\theta)=2\theta/b_\theta,\qquad
h_\omega(\theta)=\theta/(b_\theta/2+i\omega).
$$

**Theorem.** The real-time normalized observer specified below, with parameter updates at epoch boundaries, satisfies the following.

1. At any $\alpha>0$, uniformly throughout epoch $j$,
$\mathbb E_\theta[\|\rho-P_0\|_1+\|\widehat\rho-\rho\|_1]=O(a_j)$, even with wrong admissible parameter estimates.
2. For the modulated probe the parameter estimates converge almost surely for every $\theta$ if $\alpha\le1/2$. For the DC probe they do so on the entire ball if $\alpha\le1/4$, and on any prescribed compact subset with injective $h$ if $\alpha\le1/2$ (use that subset in estimation). In these regimes the three errors converge jointly in probability, and the infinite records for different parameters are mutually singular.
3. Write $D_n(\theta\Vert\beta)$ for relative entropy of the observed records through epoch $n$ for distinct fixed parameters. If the relevant responses ($h$ for DC or $h_\omega$ for modulation) differ, $D_n$ has order $S_2(n)$ whenever that sum diverges. For DC with the same $h$ it has order $S_4(n)$ whenever that sum diverges. In either case a finite sum gives mutually absolutely continuous **infinite** records and makes simultaneous consistency for that pair impossible, even in probability. Thus the two full-ball thresholds are sharp for the stated designs. The impossibility also applies to other estimators of the same record.

At either critical exponent information grows only logarithmically in elapsed time, since $S_k$ then grows linearly in $n$. Equivalence of infinite laws here means finite information for distinguishing the pair, not identical finite-time distributions.

## 2. Positivity and control of incorrect filters

For any current parameter $\beta$ run the normalized equation with $\beta$ in place of $\theta$ and residual $dY-\beta x_\beta\,dt$. At an update keep the state and change the parameter. There is no claim that this residual is Brownian for the adaptive observer. Positivity follows, for example, by propagating the linear unnormalized equation

$$
d\sigma=\mathcal L_{\beta,u}\sigma\,dt+J\sigma\,\beta^\top dY
$$

and dividing by its trace. To see this, solve
$dM=(-iuY_{\rm P}/2-b_\beta S^\dagger S/2)M\,dt+SM\,\beta^\top dY$ starting from the identity on a finite interval. The matrix flow is invertible (the inverse follows by Itô's product rule). In $\sigma=M Z M^\dagger$ the remaining equation is the positive integral iteration with derivative
$b_0 M^{-1} S M Z M^\dagger S^\dagger M^{-\dagger}$. Its Picard series has a nonzero positive semidefinite initial term and positive semidefinite increments. This proves strictly positive trace, including from a pure initial state. Normalizing gives the displayed residual equation. Bounded finite-interval coefficients on the state space and the epoch recursion give well-defined record laws. On each finite interval these laws are equivalent to Wiener measure by bounded-drift Girsanov.

We need estimates both for the adaptive state and for a hypothetical filter for fixed $\beta$ on data from $\theta$. Below $p_\beta,x_\beta$ cover both cases with the current value of $\beta$ held during an epoch. Under the true law put $dI_\beta=dW+(\theta x-\beta x_\beta)\,dt$. Matrix multiplication gives

$$
\begin{aligned}
dp_\beta&=(-b_\beta p_\beta+u x_\beta/2)\,dt-p_\beta x_\beta\beta^\top dI_\beta,\\
dx_\beta&=(-b_\beta x_\beta/2+u(1-2p_\beta))\,dt+
 (2p_\beta-x_\beta^2)\beta^\top dI_\beta .
\end{aligned}
$$

Positivity implies $x_\beta^2\le4p_\beta(1-p_\beta)\le1$ and $|2p_\beta-x_\beta^2|\le2p_\beta$.

For the matched true state the drift of $p^2$ is at most $-(2b_0+q_\theta)p^2+2|u|p^{3/2}$, bounded above by $-c p^2+C a_j^4$ by Young's inequality. For the other state Itô gives the drift

$$
(-2b_\beta+3q_\beta x_\beta^2)p_\beta^2+
 u p_\beta x_\beta-2p_\beta^2 x_\beta x\,\beta^\top\theta .
$$

The first coefficient is at most $-(2b_0-R^2)<0$. The drive costs $\epsilon p_\beta^2+C_\epsilon a_j^4$. The last term costs $\epsilon p_\beta^2+C_\epsilon x^4$ by splitting at $2R^2|x|=\epsilon$ and using $p_\beta\le1$. Since $x^4\le16p^2$, exponential convolution gives

$$
\mathbb E p^2+\mathbb E p_\beta^2\le C a_j^4
$$

throughout epoch $j$. Here and below constants may depend on the fixed design. Explicitly, for a scalar inequality $y'\le-cy+C a_j^k$, the scaled values $y(t_j)/a_j^k$ obey a recursion with multiplier $2^{k\alpha}e^{-c2^j}$ and a bounded additive term. This proves uniform boundedness at the starts and then throughout. Apply first to the true moment, then to the incorrect one. Changes of $\beta$ do not jump the observer state. Now $\|\rho-P_0\|_1\le2\sqrt p$ proves part 1 by the triangle inequality.

For fixed candidate $\beta$ let $z_\beta(0)=0$, $\dot z_\beta=-b_\beta z_\beta/2+u$. The error $x_\beta-z_\beta$ has linear damping with drift forcing bounded by $C p_\beta$ and noise coefficient bounded by $C p_\beta$. Itô and the same recursion give $\mathbb E|x_\beta-z_\beta|^2\le C a_j^4$. Also $|z_\beta|\le C a_j$ by scalar contraction. Within an epoch its difference from the steady response at the current amplitude is $O(a_j e^{-b_0(t-t_j)/2})$, even when the past amplitude was different. With $s=t-t_j$, let $H_\beta(s)=h(\beta)$ for DC and $H_\beta(s)=\operatorname{Re}(e^{i\omega s}h_\omega(\beta))$ otherwise. Thus

$$
\mathbb E_\theta\int_{t_j}^{t_{j+1}}\|\beta x_\beta-A_j H_\beta(s)\|^2dt
 \ \le\ C(T_j a_j^4+a_j^2). \tag{1}
$$

This includes the matched state and uses the actual feedback, with no derivative of the feedback law.

## 3. Linear identification, an upper information bound and a converse

Use completed epochs to compute

$$
\widehat H_n=
\frac{\sum_{j\le n} A_j\int_{t_j}^{t_{j+1}} w(s)\,dY}
     {\sum_{j\le n}T_j A_j^2},
\quad w(s)=1\ \text{(DC)},\quad w(s)=2e^{-i\omega s}\ \text{(modulated)} .
$$

As $T_j$ spans whole periods, inserting the steady signal gives exactly $h$ or $h_\omega$. When $S_2\to\infty$ the Brownian term vanishes after division, almost surely. Indeed its epoch increments form martingale differences with second moments at most $C T_j a_j^2$, and $\sum_j (S_2(j)-S_2(j-1))/S_2(j)^2<\infty$, so martingale convergence followed by Kronecker's lemma applies (separately to real and imaginary parts). The actual denominator is bounded below by $S_2(n)$. By (1) and Cauchy–Schwarz the expected absolute epoch contribution from drift error is at most $C T_j a_j^2(a_j+T_j^{-1/2})$. Divide by $S_2(j)$ and sum: this is summable since $\alpha>0$. A second application of Kronecker's lemma gives almost sure convergence of the estimator.

The modulated response is one-to-one: for any nonzero component the ratio of real to imaginary part determines $b_\theta$ as $-2\omega\operatorname{Re}(h_{\omega,i})/\operatorname{Im}(h_{\omega,i})$, then the vector follows. Zero corresponds only to zero. In contrast, the equality $h(\beta)=h(\theta)$ for a distinct pair forces nonzero, parallel, same-direction vectors with $\|\theta\|\|\beta\|=b_0$ by cross multiplication. Such pairs exist in the specified ball.

Whenever the chosen moment map is injective on the known compact parameter set, minimize Euclidean moment discrepancy there (complex moments use both parts). One explicit measurable algorithm takes a predetermined finite $1/n$-net in the set, choosing the first minimizer in a fixed order for epoch $n+1$. Continuity and compact injectivity imply almost sure consistency, including at zero. Prior to the first update take any admissible initial estimate. Estimates are held between updates. These limits also give disjoint record events of probability one for distinct true parameters.

For the converse, finite-time likelihoods of observations are obtained by running each candidate filter on the **same** path with the same controller, using that candidate's initial state. The finite-horizon change-of-drift formula gives

$$
D_n(\theta\Vert\beta)=\tfrac12\mathbb E_\theta
 \int_0^{t_{n+1}}\|\theta x-\beta x_\beta\|^2\,dt .
$$

This follows by taking expectation of the log Girsanov density, whose stochastic integral has mean zero by boundedness. Equation (1) bounds the squared space-time $L^2$ norm of the total residual by $C(1+S_4(n))$ since $\sum a_j^2<\infty$. For different responses the leading squared norm lies between positive constants times $S_2(n)$ by the gain bounds and, under modulation, period orthogonality. If $S_2$ diverges then $1+S_4=o(S_2)$, so both upper and lower bounds follow by the triangle inequality. When the DC responses coincide, the leading difference is exactly zero, giving $O(1+S_4(n))$.

If the corresponding sum is finite, entropy is bounded in both directions. On the increasing epoch sigma fields the likelihood ratios are therefore uniformly integrable by the $x\log x$ bound. Their limits are densities on the full observed path sigma field (first check on all finite epochs). Thus the two infinite laws are equivalent. Convergence in probability to a constant transfers to every absolutely continuous probability law. This rules out consistency at both parameters.

## 4. A quadratic observable distinguishes the DC pair

For DC one must still show that the order-four information really exists. Use products of observation increments on successive disjoint unit intervals. In each epoch form $M_j=T_j/2$ pairs. Let $B_j$ be the sum of the outer products, first increment times the transpose of the second, over those pairs. Define

$$
K(b)=\left(\frac{1-e^{-b/2}}{b/2}\right)^2,\qquad
Q(\theta)=h(\theta)h(\theta)^\top\big(1-K(b_\theta)/2\big).
$$

We prove uniform conditional estimates for $B_j$, given the full past at epoch start $\mathcal F_j$:

$$
\mathbb E_\theta[B_j\mid\mathcal F_j]=M_j A_j^2 Q(\theta)+O(M_j A_j^4+1),\qquad
\mathbb E_\theta[\|B_j-\mathbb E_\theta(B_j\mid\mathcal F_j)\|_F^2\mid\mathcal F_j]\le C M_j. \tag{2}
$$

The same bounds hold under each candidate's own law, at the same history. Here $F$ denotes the Frobenius norm.

**Derivation of the mean.** Conditional on the start, the control $u=A_j$ is fixed for the entire epoch. Let $E_s=\exp(s\mathcal L_{\theta,u})$. For $r<t$ within it, the raw two-time record density is

$$
\theta\theta^\top\operatorname{tr}\big[X E_{t-r} J E_r(\rho_{\rm start})\big]
$$

with times measured from the epoch start. This is the standard diffusive correlation formula. Directly, multiplying the first time increment $dY_i$ by the state just after it and taking conditional expectation yields $\theta_i J\rho\,dr$ to first order: the diffusion cross term cancels the normalization term. The subsequent conditional mean state propagates by $E$ until the second observation. Integrate over disjoint intervals, so there is no coincident-time shot-noise term. Equivalently integrate the Itô product of the running first increment with the state, then propagate the resulting integral over the second interval.

On trace-zero perturbations the $(x,p)$ generator is

$$
M=\begin{pmatrix}-b/2&-2u\\u/2&-b\end{pmatrix},\qquad b=b_\theta .
$$

In coordinates $(x,2p)$ the drive part is antisymmetric, giving contraction by $e^{-bs/2}$, and the remaining Bloch component damps at $b/2$. The unconditional stationary values are
$x_*=2ub/(b^2+2u^2)$ and $p_*=u^2/(b^2+2u^2)$. Replacing $E_r(\rho_{\rm start})$ by this stationary density costs $O(1)$ in the sum of the pair means, uniformly in the initial state, by the geometric series.

For stationary input the scalar in the density at lag $z$ is exactly

$$
x_*^2+\big[e^{zM}(2p_*-x_*^2,\ -p_*x_*)^\top\big]_1 .
$$

Indeed $J\rho_*$ has trace $x_*$, $X$-coordinate $2p_*$ and excited entry zero. Expanding on $0\le z\le2$ gives
$(4u^2/b^2)(1-e^{-bz/2}/2)+O(u^4)$ uniformly. The diagonal propagator entry is even in $u$ and the off-diagonal entry is odd by conjugation, so no cubic term appears. The integral of $e^{-b(t-r)/2}$ over $[0,1]\times[1,2]$ is $K(b)$. This proves the first part of (2).

**Conditional fluctuations.** For any fixed real unit Frobenius projection of $B_j$, reveal the full record sequentially at the ends of the pairs. Each projected single-pair product has a uniformly bounded conditional exponential moment of its absolute value at a sufficiently small positive argument: the two increments are independent Brownian increments plus bounded, possibly dependent drifts, so the absolute product is dominated by a constant times one plus their squared Brownian norms. The conditional mean of the sum of all remaining pairs is their number times the **exact** stationary pair mean plus a uniformly bounded correction, by the contraction just proved. In the Doob martingale of the projected epoch sum each difference is thus the observed pair product minus its stationary mean plus a bounded term. This reasoning is within the epoch with fixed control, with no independence assumption on observed pairs.

Consequently each difference has mean zero conditionally and a uniform conditional exponential moment of its absolute value. Taylor's inequality and iteration give, for $|z|\le z_0$ and a real unit projection $U$,

$$
\log\mathbb E\!\left[\exp\!\left(z\langle U,B_j-\mathbb E[B_j\mid\mathcal F_j]\rangle_F\right)\mid\mathcal F_j\right]\le C M_j z^2 . \tag{3}
$$

The second moment estimate in (2) follows by summing the conditional second moments of the martingale differences coordinatewise.

## 5. Completion of the threshold proof

If $S_4$ diverges, estimate $Q$ by

$$
\widehat Q_n=\frac{\sum_{j\le n} A_j^2 B_j}{\sum_{j\le n} M_j A_j^4}.
$$

Equation (2) gives conditional bias in the numerator at most $C\sum_{j\le n}(M_j a_j^6+a_j^2)$, which is $o(S_4(n))$. The centered epoch increments have second moments bounded by $C M_j a_j^4$. As in Section 3, martingale convergence and Kronecker's lemma give almost sure consistency. The denominator is at least $S_4(n)/2$. Now $K$ is strictly decreasing by its integral expression. For equal nonzero $h$ the second moment $Q$ determines $b$, which determines the coupling vector. Thus the joint map $(h,Q)$ is injective everywhere. Use the finite-net procedure of Section 3 on these two empirical moments for DC on the full ball. This and part 1 prove joint convergence.

For a DC pair with identical $h$ and distinct parameters, project onto $U=(Q(\theta)-Q(\beta))/\|Q(\theta)-Q(\beta)\|_F$. By (2) the difference of the two conditional means in this direction at the same history is at least $c M_j a_j^2$ for all sufficiently large $j$ if $\alpha\le1/4$: then $M_j a_j^2\to\infty$ and $a_j\to0$. The bound is uniform in history because both initial conditional states are allowed to be arbitrary and $A_j$ is common to both candidate laws on that history. The entropy inequality $D(P\Vert P')\ge\mathbb E_P f-\log\mathbb E_{P'} e^f$ (Jensen applied after changing measure) with $f$ the projected statistic centered under the second law and multiplied by $z=\epsilon a_j^2$, together with (3), gives conditional epoch entropy at least
$(c\epsilon-C\epsilon^2)M_j a_j^4$. Take fixed small positive $\epsilon$ and sum by the entropy chain rule. This proves the missing lower bound. In particular the boundary $\alpha=1/4$ is included, even though an individual late epoch need not become reliable.

**Interpretation.** With $b_0=1$ and one channel, $4/5$ and $5/4$ have the same DC slope $40/41$. The damping rates $41/25$ and $41/16$ differ. A single nonzero frequency separates them through phase at first order. At zero frequency their adjacent-bin correlations first separate at second order in amplitude. Information therefore accumulates on different time scales while the target error still vanishes. The construction uses calibrated channels, known background loss, a dark target and a common bounded epoch gain. It makes no assertion of an optimal rate over all possible controls, or of a model-independent threshold.

See [source comparisons](README.md) and [deterministic checks](verify.py).
