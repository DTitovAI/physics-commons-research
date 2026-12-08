# Nonlinear feedback with persistent noise: mixing the physical laws of continuous quantum filters

Denis Titov (DTitovAI), Independent researcher · 8 December 2026  
[PC-3407](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3407) · [Scope, prior work and reproduction](README.md)

## 1. Statement and checkable hypotheses

The question asks for **sufficient hypotheses**. The first result applies to noncommuting diffusive measurements in any finite dimension. It gives a rate that can be made independent of all the measurement strengths. The second result treats a feedback qubit with two long-lived regions. It includes gains outside the first theorem, an ordering of stationary errors, and finite-noise bounds on passage times in both directions.

Use density matrices of dimension $d\ge2$, the full trace norm $\|\cdot\|_1$ and independent real Brownian coordinates. Put

$$
\mathcal D[C]X=CXC^\dagger-\tfrac12\{C^\dagger C,X\},\qquad
h_j(x)=\operatorname{tr}((C_j+C_j^\dagger)x),\quad
B_j(x)=C_jx+xC_j^\dagger-h_j(x)x .
$$

The fixed observed operators $C_j$ are arbitrary finite matrices. The unobserved generator at control state $z$ is

$$
\mathcal L_z X=-i[H_z,X]+\sum_k\mathcal D[L_{k,z}]X,\qquad
\mathcal A_z=\mathcal L_z+\sum_j\mathcal D[C_j].
$$

Unobserved loss, including measurement inefficiency, can be included in $\mathcal L_z$. A controlled Hamiltonian can also have a component $-i\sum_{j\in J}f_j(z)[F_j,X]$ in the generator, **in addition** to $\mathcal L_z$, provided $C_j=-iF_j$ with $F_j=F_j^\dagger$ for these channels. They have zero signal and a recorded random rotation. The default case is $J=\varnothing$. Extend $f$ by zero in other coordinates. Write

$$
\mathcal M_z X=\mathcal A_z X-i\sum_{j\in J} f_j(z)[F_j,X].
$$

For state feedback set $z=x$. For a matched observer keep both coordinates, with the controller driven by its own estimate:

$$
\begin{aligned}
 dY &= h(x)\,dt+dW,\\
 dx &= \mathcal M_z x\,dt + \sum_j B_j(x)(dY_j-h_j(x)\,dt),\\
 dz &= \mathcal M_z z\,dt + \sum_j B_j(z)(dY_j-h_j(z)\,dt).
\end{aligned} \tag{1}
$$

The last equation uses the same physical measurement record. The observer may start at any density, even orthogonal to the plant. All feedback is time homogeneous and Lipschitz on the state space, in particular the generator as a linear map and the real vector $f$.

Assume the two finite-dimensional tests

$$
\begin{aligned}
 \inf_{z,\ v\perp w,\ \|v\|=\|w\|=1}
 \sum_k |v^\dagger L_{k,z}w|^2 &\ge\alpha>0,\\
 \|(\mathcal L_z-\mathcal L_{z'})u\|_1&\le L\|z-z'\|_1 \quad\text{for all densities }u,\qquad L<\alpha .
\end{aligned} \tag{2}
$$

These conditions are on the **unobserved** part alone. One way to get $\alpha$ is an unobserved reset $\gamma(\tau\operatorname{tr}X-X)$ with $\tau\ge sI$, giving $\alpha=\gamma s$. Fixed extra jump operators can only help the first test. For Hamiltonian feedback alone a valid $L$ is twice an operator-norm Lipschitz bound for $H_z$. There is no smallness restriction on the gain in $f$.

**Theorem 1.** Let $\eta=\alpha-L$ and $G$ be a Lipschitz bound for $h+f$ from trace norm to Euclidean norm. Define

$$
 b=\sqrt{1-\exp(-G^2/\eta)},\quad
 A=\max(1,4G/\sqrt\eta),\quad
 T=\eta^{-1}\log\frac{4A}{1-b},\quad q=(1+b)/2 .
 \tag{3}
$$

There is a unique invariant law $\pi$ for state feedback and a unique law $\pi_\Delta$ for the pair, the law of $(x,x)$ with $x\sim\pi$. For all initial states, with $W_1$ using trace norm and its sum for pairs,

$$
\begin{aligned}
 W_1(P_t(x,\cdot),\pi)&\le 2q^{\lfloor t/T\rfloor},\\
 W_1(P_t^{\rm obs}((x,z),\cdot),\pi_\Delta)&\le
 2e^{-\alpha t}+4e^{-\alpha t/2}+4q^{\lfloor t/(2T)\rfloor}.
\end{aligned} \tag{4}
$$

**Uniform version.** If $f=0$ and
$$
 J_0=\frac{2L}{d\alpha}+\frac{2L}{\eta}<1 ,
$$
one can instead use
$$
 A=4(1+L/\eta),\qquad
 s_*=\eta^{-1}\log\frac{2(1+2A)}{1-J_0},\qquad
 T=2s_*,\qquad q=(1+J_0)/2. \tag{5}
$$
These constants hold simultaneously for any finite number and strength of the fixed observed channels with the same unobserved bounds. This is a sufficient rate, with no optimality claim. Section 5 gives stationary leakage tests.

## 2. Stability on one record

For the proof use the adjusted observation $dR=dY+f(z)\,dt$. In (1) this cancels the additional Hamiltonian in both equations because $B_j(u)=-i[F_j,u]$ on $J$. Conditional on a given history of $R$, $z$ drives itself using $\mathcal A_z$, and $x$ uses that control. In state feedback the drift of $R$ is $h(x)+f(x)$. The change of observation is invertible given the initial observer, by solving its equation and subtracting the integrated feedback. We compare **laws of $R$** for different initializations.

With Wiener reference law for $R$ on a finite interval, the state on a given record is the normalization of
$$
 dX=\mathcal A_z X\,dt+\sum_j (C_jX+XC_j^\dagger)dR_j . \tag{6}
$$
For the observer take its own normalization for $z$. Itô's formula for $X/\operatorname{tr}X$ gives the asserted equation. The trace of (6) is a strictly positive stochastic exponential with integrand $h(x)$. For the adjusted physical law use the stochastic exponential with bounded integrand $h(x)+f(z)$, which need not equal that trace. This gives (1) by Girsanov. Where a trace is used as a likelihood below, we use the raw record with the full generator (Section 3), or set $f=0$ (Section 4).

Here and below positivity can be checked pathwise. Solve $dU=\sum C_jU\,dR_j$, $U_0=I$. The inverse solves the inverse linear Itô equation, so $U$ is nonsingular. Writing $X=U V U^\dagger$ gives an ordinary, random-coefficient equation for $V$ whose drift is the inverse congruence applied to
$$
 \mathcal L_z X-\tfrac12\sum_j\{C_j^\dagger C_j,X\}.
$$
On the kernel of a nonzero positive matrix, the drift is strictly inward by (2), by decomposing it into rank-one matrices. This remains true after congruence. Initially singular states enter the interior immediately by the first-order expansion on the kernel, and a first subsequent contact from inside is impossible by the sign of the derivative there. The trace cannot reach zero by the bounded-integrand exponential up to any putative exit. Local solutions therefore extend globally. The same arguments apply to adapted frozen controls and to either component. Normalized coefficients on the compact state space are Lipschitz, giving uniqueness, the Feller property and the Markov property in the indicated variables.

For positive definite densities $x,y$, let $M,m$ be the largest and smallest ratios $v^\dagger xv/v^\dagger yv$. Define
$$
 D=\log(M/m),\qquad r(x,y)=\tanh(D/4).
$$
Set $r=1$ for distinct states if either is singular and $r(x,x)=0$. This is a bounded metric by multiplication of order bounds and subadditivity of $\tanh$ on the positive axis. For $\delta=\|x-y\|_1$,
$$
 \delta/2\le\frac{(M-1)(1-m)}{M-m}
 \le r,\qquad \delta/2\le\min(M-1,1-m) . \tag{7}
$$
For the first inequality take the positive-spectral projection of $x-y$. If it has $y$-mass $u$, its excess is at most both $(M-1)u$ and $(1-m)(1-u)$. Maximize their minimum. At fixed $M/m$ the resulting expression is maximized at $Mm=1$. Equality of the states is treated separately.

Compare two state-feedback filters on **one** adjusted record. We claim
$$
 r(x_t,y_t)\le e^{-\eta t} r(x_0,y_0). \tag{8}
$$
The simultaneous congruence above preserves order ratios, and scalar normalizations cancel from $D$. Thus we can differentiate the log ratio spread using ordinary finite variation, with current test vectors pulled back to the original coordinates. At an extremum $\mu=M$ or $m$ the normalized contact satisfies $xv=\mu yv$. For unit $v$, write $u=v^\dagger yv$. In the derivative of the log ratio the term, up to a scalar common to both extrema, is
$$
 \frac{v^\dagger(\mathcal L_x x-\mu\mathcal L_y y)v}{\mu u}.
$$
Indeed the two raw traces rescale the ratio by their quotient, and the remaining observed anticommutators vanish at contact. For a multiple extremum the upper derivative of the maximum uses the largest of the contact derivatives, and the lower derivative of the minimum the smallest. This follows by taking convergent subsequences of extremizing unit vectors in the congruence coordinates. The following bounds hold at every contact.

At a maximum, $My-x\ge0$ has $v$ in its kernel and trace $M-1$. The common generator $\mathcal L_y$ gives numerator at most $-\alpha(M-1)$. The difference applied to $x$ is traceless Hermitian, so its expectation is at most $L\delta/2\le L(M-1)$. At a minimum, $x-my$ gives analogously a numerator at least $\eta(1-m)$. Using $Mu\le1$ at the maximum, $u\le1$ at the minimum, we conclude
$$
 D'\le-\eta\big[(M-1)+(1/m-1)\big]
 \le-2\eta(e^{D/2}-1),\quad r'\le-\eta r(1+r).
$$
Integration gives (8), starting at arbitrarily small positive times for singular inputs. For a plant and observer with the **same applied control**, no difference term is needed and (8) holds with $\alpha$ in place of $\eta$.

## 3. Changing the record law

Contraction of two estimates on one record is insufficient by itself for mixing the physical laws. Write $\mathbb P_x$ for the physical adjusted record law on an interval of length $u$ from state feedback started at $x$. Its drift is the adapted function $(h+f)(x_t(R))$. By bounded-drift Girsanov, (7) and (8),
$$
 {\rm KL}(\mathbb P_x\|\mathbb P_y)
 =\tfrac12\mathbb E_x\int_0^u |(h+f)(x_t)-(h+f)(y_t)|^2dt
 \le (G^2/\eta)r(x,y)^2 .
$$
Total variation (supremum over events) is at most both $b$ and $G r(x,y)/\sqrt\eta$. Indeed the affinity is at least $\exp(-{\rm KL}/2)$ by Jensen and total variation is at most the square root of one minus the squared affinity by Cauchy–Schwarz.

Use $d_A=\min(1,Ar)$ and a function $g$ of Lipschitz constant one in this cost, shifted into $[0,1]$. Adding and subtracting the expectation of the second state's output on the first law yields
$$
 |P_u g(x)-P_u g(y)|\le A e^{-\eta u} r(x,y)+
 \|\mathbb P_x-\mathbb P_y\|_{\rm TV}. \tag{9}
$$
At $u=T$ from (3) divide by $d_A$. For $Ar<1$ this gives at most $1/4+1/4$. For $Ar\ge1$ it gives at most $b+(1-b)/4$. Both are at most $q$. Only continuous test functions in the ordinary state topology are needed. The Feller property preserves continuity, so iterating this Lipschitz bound does not require a topology assumption on $r$ at the boundary. Existence of an invariant law follows by time averaging on the compact state space. For any trace-norm 1-Lipschitz test, division by two makes it 1-Lipschitz in $d_A$. Applying the block bound and then the remaining time as an oscillation contraction proves the first line of (4) by Wasserstein duality, and uniqueness.

For the observer pair, wait $t/2$ and condition on its state $(x,z)$ at that time. On the next interval compare to the diagonal pair $(z,z)$. With the observer initialization fixed, its control is a fixed functional of the raw $Y$ path. Revert to $Y$, absorb the full feedback Hamiltonian into the generator, and use the trace of (6) with this full generator as the physical likelihood. For this frozen observer the instrument is linear and positive in the initial plant. The two record laws therefore have total variation at most $\|x-z\|_1/2$, by positive and negative parts and trace preservation in expectation. This is at most $e^{-\alpha t/2}$. Couple records maximally on that interval. On the equal-record part the observers coincide and the final plant differs by at most $2e^{-\alpha t}$ from its observer. On the other part the diameter is four. Combining this with diagonal mixing for $t/2$ proves the second line of (4). The diagonal law is invariant, and the bound rules out all others.

## 4. A block estimate uniform in the measurement operators

For this section $f=0$, so $R=Y$. The bound (3) can become poor when the measurement is strong. The argument here uses two facts about an observer run as a fixed functional of its record.

Start a diagonal process at $x$ and a separate controller filter at $z$ driven by the same raw record. Denote their normalized states by $x_s,z_s$ and the unnormalized first state by $X_s$. Let $\widetilde X_s$ start at $x$ but use $\mathcal A_{z_s}$ instead of $\mathcal A_{x_s}$. Under Wiener reference measure,
$$
 \mathbb E^0\|X_u-\widetilde X_u\|_1
 \le\int_0^u\mathbb E^0\|(\mathcal L_{x_s}-\mathcal L_{z_s})X_s\|_1\,ds
 \le (2L/\eta)r(x,z). \tag{10}
$$
For the first step use variation of constants for the linear filter with the controller frozen as a path functional. The homogeneous propagator from $s$ to $u$ is positive, with conditional trace preservation in expectation, also for random positive inputs measurable at $s$. Thus the conditional expected trace norm of any Hermitian input cannot increase, by its Jordan decomposition. The only inhomogeneous term is the indicated drift times $ds$. This formula follows directly from the product rule with the inverse fundamental matrix of the linear SDE in finite dimension. In the second step use (8), (7) and $\mathbb E^0\operatorname{tr} X_s=1$.

Consequently the distance of the two diagonal record laws from $x,z$ is bounded by
$$
 \|\mathbb P_x-\mathbb P_z\|_{\rm TV}
 \le (L/\eta) r(x,z)+\tfrac12\|x-z\|_1
 \le (1+L/\eta)r(x,z).
$$
Here the first comparison uses (10) on the traces. The second uses linearity with frozen controller, changing the plant alone from $x$ to $z$. This proves the **local** block contraction for (5) when inserted in (9).

For a global estimate fix one reference controller initial state $z$ for all $x$. Define
$$
 K_u g(x)=\mathbb E^0[(\operatorname{tr}\widetilde X_u)g(z_u)] .
$$
It is an affine function $\operatorname{tr}(B x)$ with $0\le B\le I$ for $0\le g\le1$. Using (8) on one record and (10) on likelihoods, for $d_A$-Lipschitz $g$ as before,
$$
 \|P_u g-K_u g\|_\infty\le A e^{-\eta u}+L/\eta. \tag{11}
$$
It remains to show that the means of the two states before this last block have become close.

For a fixed $z$, the semigroup generated by $\mathcal A_z$ contracts the trace norm of traceless Hermitian matrices by $e^{-d\alpha t}$. In fact subtract $\alpha(\operatorname{tr}(\cdot)I-d\,\mathrm{id})$ from the generator. The remainder is trace preserving in generator sense, and is inward or tangent on every positive kernel by (2). Its exponential is positive. One elementary proof first adds $\epsilon(\operatorname{tr}(\cdot)I-d\,\mathrm{id})$ for strict inwardness, then passes to the limit. On traceless matrices the subtracted generator acts as $-d\alpha$ times the identity, proving the claim by the trace-norm contraction of a positive trace-preserving map.

For state feedback, the actual mean obeys the fixed linear equation plus the traceless forcing $\mathbb E[(\mathcal L_{x_t}-\mathcal L_z)x_t]$ of trace norm at most $2L$. Duhamel's formula gives for two arbitrary starts
$$
 \tfrac12\|\mathbb E_x x_u-\mathbb E_y x_u\|_1\le e^{-d\alpha u}+2L/(d\alpha).
$$
Apply this to the first block and (11) to the second. Since $K_u g$ is an effect evaluated on the mean,
$$
 \operatorname{osc}(P_{2u}g)\le e^{-d\alpha u}+2A e^{-\eta u}+J_0.
$$
For $u=s_*$ this is at most $q$ from (5). This handles $Ar\ge1$. For $Ar<1$ the ratio in the local estimate is at most $e^{-2\eta s_*}+1/4\le1/2$. This closes the proof of the uniform version and completes Theorem 1.

## 5. Leakage and a noncommuting example

Let $P$ project onto the target, $Q=I-P$, $\ell(x)=\operatorname{tr}Qx$. If
$$
 \operatorname{tr}(Q\mathcal M_x x)\le a_0-b_0\ell(x),\qquad b_0>0 ,
$$
then $\pi\ell\le a_0/b_0$ by invariance and $\pi\{\ell\ge v\}\le a_0/(b_0v)$ for $v>0$, also for the plant of the stationary pair. This scalar test can use the actual Hamiltonian, including the extra recorded rotations.

For example take reset rate $\gamma$ to a strictly positive density $\tau$, cooling jumps $\sqrt{\kappa}|p\rangle\langle j|$ from an orthonormal basis of $Q$ into a fixed unit vector of $P$, and observed channels commuting with $P$. Take feedback Hamiltonian $H_x=i g[P,x]$, $g\ge0$. Additional fixed Hamiltonians commuting with $P$ are allowed. Then
$$
 \operatorname{tr}(Q\mathcal A_x x)=\gamma\operatorname{tr}(Q\tau)
 -(\gamma+\kappa)\ell(x)-g\|[P,x]\|_{\rm HS}^2 .
$$
This follows by cyclicity of trace. Condition (2) holds with $\alpha=\gamma\lambda_{\min}(\tau)$, $L=g$ if $g<\alpha$, since $\|[P,x-y]\|_\infty\le\|x-y\|_\infty\le\|x-y\|_1/2$. This feedback is not generally diagonal in the measured basis. For a concrete qubit take $\gamma=1$, $\tau=I/2$, $\kappa=4$, $g=1/20$, and observe any multiple of $Q$. Then $J_0=29/90$ and mean stationary leakage is at most $1/10$. More general, mutually noncommuting channels are allowed in Theorem 1 itself. For this example one can also achieve nonzero observed coherences by choosing a reset state with an off-diagonal entry and adjusting $\alpha$.

## 6. A two-basin model at unrestricted dissipative feedback gain

Here is a second sufficient regime, with explicit metastable times. Use a qubit with target $|0\rangle$, measured projector $Q=|1\rangle\langle1|$, $C=\sqrt{2D}\,Q/2$, $D>0$. Write $x,z$ now for the excited probabilities of plant and estimate. The unobserved jumps are $\sqrt a\,|1\rangle\langle0|$ and $\sqrt{b+Kz}\,|0\rangle\langle1|$, with $a,b>0$, $K\ge0$, and there is no Hamiltonian. These jumps are the persistent excitation and feedback-enhanced cooling. We use the matched filter, with no direct observation of the jumps. Taking populations in (1) gives
$$
\begin{aligned}
 dx&=[a-(a+b+Kz)x]\,dt+\sqrt{2D}\,x(1-x)dW,\\
 dz&=[a-(a+b+Kz)z+2D z(1-z)(x-z)]\,dt
          +\sqrt{2D}\,z(1-z)dW .
\end{aligned} \tag{12}
$$
In particular on the diagonal the drift is $a-F(x)$ with $F(x)=(a+b)x+Kx^2$. This example is nonlinear even on diagonal density matrices when $K>0$.

**Theorem 2.** At every gain this SME has a unique stationary law on identical diagonal density matrices for plant and observer. The excited population has density
$$
 p_D(x)=\frac{1}{Z_D}\frac{e^{G(x)/D}}{x^2(1-x)^2},\qquad
 G(x)=-a/x-B/(1-x)+(a-b)\log\frac{x}{1-x},\qquad B=b+K . \tag{13}
$$
For $K>0$ the mean stationary leakage is **strictly decreasing** with measurement strength $D$. Its limiting values as $D$ increases from zero to infinity are $F^{-1}(a)$ and $a/(a+B)$. At high strength,
$$
 \mathbb E_D x=\frac{a}{a+B}+
 \frac{2KaB}{(a+B)^2}\frac{\log(D/\sqrt{aB})}{D}+O(D^{-1}) . \tag{14}
$$
For $K=0$ the mean is constant. The state-feedback population has $W_1$ mixing bound $e^{-(a+b)t}$ for absolute-distance cost. For the full plant-observer pair with sum trace cost a uniform mixing bound is
$$
 (6+4Kt)e^{-(a+b)t}+6 e^{-(a+b)t/2}. \tag{15}
$$
This rate is independent of $D$. The entire bound can be capped by the diameter four. Section 7 gives two-way residence estimates.

**Proof.** The endpoints have strictly inward drift and zero volatility. The scalar equation stays in the interval, and the full SME preserves positivity as in Section 2 (the two opposite jumps have a strictly positive joint bound in (2) even if the feedback Lipschitz test fails). On the diagonal, synchronous population solutions with the same innovations preserve order by pathwise uniqueness. Their expected distance shrinks at least as $e^{-(a+b)t}$ by the difference quotient of $F$. Both endpoints enter the interior immediately. The diagonal stationary scalar solution defines an invariant state and pair by using zero coherences and setting $z=x$. The zero-current density follows by $G'=(a-F(x))/(x^2(1-x)^2)$. For clarity, existence follows by compactness, an invariant law has no endpoint atoms by immediate entrance, and interior stationarity gives the usual constant-current ODE in distributions, hence a smooth interior density. A nonzero constant current would give opposite signs near the two ends, by the integrating factor $e^{-G/D}$ and its divergent integral at either end. Thus (13) is the unique normalized law.

Write $m=a+b$. In (12) the difference $x-z$ solves a linear multiplicative equation with drift coefficient $-m-Kz-2D z(1-z)$, so $\mathbb E|x_t-z_t|\le e^{-mt}$. Couple $x$ to a stationary scalar solution $y$ using the same innovations. The error drift compared with $a-F(x)$ is $Kx(x-z)$. The local time at zero of $x-y$ vanishes since the diffusion coefficient is Lipschitz (the occupation estimate is bounded by a constant times the strip width). Tanaka's formula now gives $\mathbb E|x_t-y_t|\le (1+Kt)e^{-mt}$. 

Plant coherence $c$ has multiplicative drift $-(m+Kz)/2-D/4$ and noise coefficient $\sqrt{2D}(1/2-x)$. Its expected magnitude is at most $\tfrac12 e^{-(m/2+D/4)t}$. Observer coherence has the same drift with extra $2D(1/2-z)(x-z)$, and noise coefficient $\sqrt{2D}(1/2-z)$. In particular its expected magnitude is bounded by
$$
 \tfrac12 e^{-rt}+\tfrac D2\int_0^t e^{-r(t-u)}e^{-mu}\,du,\qquad r=m/2+D/4,
$$
using $|\hat c|\le1/2$. The integral with its prefactor is at most $2e^{-mt/2}$ by extracting $e^{-mt/2}$ and integrating $e^{-D(t-u)/4}$. Each trace distance to the diagonal stationary comparison is at most twice the population discrepancy plus twice the coherence magnitude. The sum of the two population contributions is bounded by $(6+4Kt)e^{-mt}$ and the two coherence terms by $6e^{-mt/2}$. This gives (15), proves uniqueness on the pair and also covers state feedback by diagonal initialization.

An alternative coherence estimate retains the strong-measurement exponent. Use the same-record log-odds of the two populations. With odds logarithms $v,w$ the difference satisfies
$$
 (v-w)'=a(e^{-v}-e^{-w})-(b+Kz)(e^v-e^w).
$$
This implies $|v-w|'\le-4\sqrt{ab}\sinh(|v-w|/2)$. Hence $|x_t-z_t|\le\tanh(|v-w|/4)\le e^{-2\sqrt{ab}t}$. The extra integrated drift is at most $D/(2\sqrt{ab})$. Thus the observer magnitude also has the bound $\tfrac12\exp(D/(2\sqrt{ab})-rt)$. The coherence contribution in (15) can consequently be replaced by the smaller of $6e^{-mt/2}$ and $(1+e^{D/(2\sqrt{ab})})e^{-rt}$.

To see the strict ordering, $G$ increases to its unique maximum at $F^{-1}(a)$ and then decreases. For $D_2>D_1$ the density ratio $p_{D_2}/p_{D_1}$ tends to infinity at either end and has one minimum. It crosses one exactly twice, from above, then from below. Under the monotone change of variable $u=F(x)$ the signs persist, and both distributions have mean $a$ by stationarity. For any strictly concave function of $u$, subtract its secant through the two crossings. This does not affect the comparison of expectations, and the remaining integrand times the density difference is strictly negative except at crossings and possible endpoints. Apply this to $F^{-1}$ for $K>0$. Concentration at the unique maximum gives the low-strength limit, for example by factoring out a fixed integrable density from (13) and applying the exponential bound outside any neighborhood.

For the high-strength estimate let $\nu=(a-b)/D$ and
$$
 I_j=\int_0^\infty u^{\nu+j-1}\exp[-(a/u+Bu)/D]\,du .
$$
Set $u=x/(1-x)$. The common constant cancels to give
$$
 \mathbb E_D[x(1-x)]=I_0/(I_{-1}+2I_0+I_1),\qquad
 (a+B)\mathbb E_D x=a+K\mathbb E_D[x(1-x)].
$$
For fixed $a,b,K$ as $D$ increases, $I_0=2\log(D/\sqrt{aB})+O(1)$. Indeed split at $a/D,D/B$. The tails are bounded by substitution and on the middle interval replacing $u^\nu$ by one costs $O(\log^2 D/D)$. Replacing the exponential by one there costs $O(1)$ by integration against $du/u$. Also $I_1=D/B+O(\log D)$ by scaling $u=Dt/B$. The scaled factor $(D/B)^\nu$ is $1+O(\log D/D)$, the integral of $t^\nu e^{-t}$ is $1+O(1/D)$ and dropping $e^{-aB/(D^2t)}$ costs $O(1/D)$ or less by $1-e^{-v}\le\sqrt v$. Inversion gives $I_{-1}=D/a+O(\log D)$. This proves (14).

## 7. Residence times with an explicit error bound

Define residence by **first crossing** of a specified population threshold, rather than by the time until a transition is irreversible. A short spike can count as a crossing. For state feedback, or the stationary matched pair, consider either $u=x$ near zero or $u=1-x$ near one. In either case
$$
 du=[p-H(u)]dt+\sqrt{2D}\,u(1-u)dW',\qquad
 0\le H(u)\le M u,\quad M=a+b+2K ,
$$
where $(p,H)=(a,F)$ or $(B,(a+b+2K)u-Ku^2)$, respectively. As $D$ grows, the two endpoints are relevant since (14) and its proof give convergence of the stationary law to masses $B/(a+B)$ at zero and $a/(a+B)$ at one.

For $0<c<1$, $0\le u_0<c$, let $\tau_c$ be the first time $u=c$. Set
$$
 R=(1-c)^{-2},\quad e=p/D,\quad
 V=e[1+R\log(1+c/e)],\quad U=cR/D.
$$
Whenever $MV<p$,
$$
 \frac{c-u_0}{p}\le\mathbb E\tau_c\le
 t_+=\frac{c-u_0+MU}{p-MV}. \tag{16}
$$
For each $s>0$,
$$
 0\le\frac{p+s u_0}{p+sc}-\mathbb E e^{-s\tau_c}
 \le\frac{s(M+s)}{p+sc}(U+V t_+). \tag{17}
$$
In particular from an endpoint the residence time converges to an exponential variable of mean $c/a$ or $c/(b+K)$, with mean and fixed-transform errors of order $\log(D/p)/D$ for fixed physical rates and threshold. For an interior starting point the limit has an extra atom of weight $u_0/c$ at zero, with the remaining weight on that same exponential distribution. This distinction matters if timing starts at entry into a basin.

To prove the bounds choose $h(0)=0$ and $h'(x)=\int_x^c[(y+e)(1-y)^2]^{-1}dy$. Then $0\le h\le cR$ by changing the integration order, and $0\le h'\le R\log(1+c/e)$. Its generator on the stopped interval is bounded above by
$$
 pR\log(1+c/e)-D x^2/(x+e)\le D(V-x).
$$
For $\tau=\tau_c\wedge t$, integration gives $\mathbb E\int_0^\tau u_s ds\le U+V\mathbb E\tau$. Applying the drift identity to $u$ itself yields $(p-MV)\mathbb E\tau\le c-u_0+MU$. Pass to the limit by monotone and bounded convergence, using $u_{\tau_c}=c$, and use the drift upper bound $p$ for the other side of (16). Applying Itô's formula to $e^{-st}u_t$ up to $\tau_c$ shows that the difference on the left of (17) is exactly
$$
 \frac{s}{p+sc}\mathbb E\int_0^{\tau_c}e^{-st}\big[H(u_t)+su_t\big]dt,
$$
which proves (17).

At any fixed $D>0$ an exact additional expression is
$$
 \mathbb E_{u_0}\tau_c=
 \int_{u_0}^c e^{-G_*(y)/D}
 \int_0^y\frac{e^{G_*(z)/D}}{D z^2(1-z)^2}\,dz\,dy,\tag{18}
$$
where $G_*=G$ or $G_*(y)=G(1-y)$, respectively. The positive inner integral times the outer factor tends to $1/p$ at zero by l'Hôpital's rule. Its derivative stays bounded there: near zero integrate the inner integral by parts using the derivative of $e^{G_*/D}$ and the smooth factor $1/(p-H(z))$. After multiplying by $e^{-G_*(y)/D}$ the remainder is $O(y^2)$ because $G_*'(z)$ is bounded below by a positive constant times $1/y^2$ for $0<z<y$ small. The linear first-order equation for the integrand then gives the derivative bound. The bounded solution (18) has generator $-1$ and value zero at $c$. Stopping in the interior and at a bounded time proves the formula, since zero is inaccessible from inside by strict positivity of the filter. One may start at zero by waiting a vanishing deterministic time, applying the stopped identity after it and using continuity and bounded convergence.

For the more general matrix case a useful local criterion is as follows. In a chosen basin, any nonnegative bounded smooth function $v$ vanishing on the reachable exit with $-b_+\le \mathcal Gv\le-b_-<0$ gives $v/b_+\le\mathbb E\tau\le v/b_-$ by the identical stopping argument, where $\mathcal G$ is the Itô generator of (1) on the chosen state space. No assertion that every model has metastable basins is needed.

## 8. Limits and context

The existence and rates above are for the stated hypotheses. In particular (2) excludes many sparse or purely observed generators, there is no delay or parameter mismatch, and the two-basin asymptotics are for (12). A targeted subspace need not be invariant. We do not deduce mixing of physical state laws merely from filter stability, or convergence in total variation of the quantum state process.

The [review by Liang et al.](https://arxiv.org/pdf/2609.06111#page=40) asks about the nonlinear feedback extension. Normalized and linear filtering, projective comparison, and invariant-law results for uncontrolled trajectories are established tools. The point of Sections 2–4 is to quantify the controlled generator mismatch and pass to actual record laws, including the strength-uniform two-block argument. Section 6 uses the feedback-dependent population drift rather than the linear thermal drift. The unforced population law and strong-measurement first-passage phenomena at $K=0$ have earlier treatments by [Bauer and Bernard](https://arxiv.org/abs/1308.0793). We use them as background, with no novelty claim for those limits. [Further sources and checks](README.md).
