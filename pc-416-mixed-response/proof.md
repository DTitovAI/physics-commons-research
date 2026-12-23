# Sharp finite-time response bounds with mixed rate changes and with memory

## 1. Scope and results

[PC-416](https://openrsi.foundation/openrsi-physics/commons/p/PC-000416/) asks when entropy production controls the response of monitored quantum currents. The answer depends both on the perturbation and on the permitted current. This paper gives optimal universal bounds in terms of the stated aggregate resources. It also gives a test when the experiment and statistic class are fixed. All optimizations use fixed preparation under differentiation. No perturbation of the Hamiltonian, receiver, initial state or observation time is included.

Take finite-dimensional, time-independent GKSL dynamics on $[0,\tau]$, with a finite list of physical jumps in resolved pairs $L_-=rL_+^\dagger$, $r>0$. The entropy flow for a forward jump is $s=-2\log r$, and for a reverse jump it is $-s$. This is the algebraic local detailed balance convention with affinities allowed, including thermochemical driving. A single undriven Gibbs bath would be a further restriction. All rates and resources below are at the operating point. Physical log-rate slopes $w_k$ mean $\dot L_k=w_kL_k/2$, where dot denotes parameter derivative. Normalize $\max|w_k|=1$ by rescaling the parameter. Let $R$ be the derivative of the mean, $V>0$ the variance and $\mathcal P=R^2/V$. Use
$$
 A=\int_0^\tau\sum_k\operatorname{tr}(\rho_t L_k^\dagger L_k)\,dt,\qquad
 \Sigma=S(\rho_\tau)-S(\rho_0)+\sum_k s_k\,\mathbb E N_k .
$$
Here $N_k$ are the underlying resolved counts, irrespective of the receiver. Assume $0<A<\infty$. The record alone is monitored without acting back on the dynamics. Entropy and activity are those of the physical system, with no thermodynamic charge assigned to recording or computation. A zero activity gives zero first-order regular response.

Write $z(x)$ for the unique $0\le z<1$ with $2z\operatorname{artanh}z=x$ and put $H(x)=z(x)^2$. In each pair define
$$
 h=(w_++w_-)/2,\qquad d=(w_+-w_-)/2,\qquad |h|+|d|\le1 .
$$
Kinetic perturbations have $d=0$. Pure affinity perturbations have $h=0$.

**Theorem 1 (ordinary physical currents).** For signed pair counts with deterministic antisymmetric increments, group pairs by prescribed values $(|h_i|,|d_i|)$ with total traffic $A_i$ per group. Omit zero traffic groups. The exact universal ceiling is
$$
 \boxed{\ \max_{\sigma_i\ge0,\ \sum_i\sigma_i=\Sigma}
 \sum_i A_i\big[|d_i|+|h_i|z(\sigma_i/A_i)\big]^2\ }. \tag{1}
$$
The maximum is realized by independent stationary finite rings with constant current gains. The upper bound allows deterministic time-dependent bounded gains, arbitrary Hamiltonian and arbitrary fixed transient preparation. Fixing additional microscopic features can reduce the optimum.

If only $|d|\le D\le1$ is prescribed, the sharp bound simplifies to $A[D+(1-D)z(\Sigma/A)]^2$. If its traffic-weighted mean $m$ is also known, put $\lambda=m/D$ for $D>0$. The sharp bound becomes
$$
 \boxed{\ A\max_{(1-\lambda)x+\lambda y=\Sigma/A}
 \big\{(1-\lambda)H(x)+\lambda[D+(1-D)z(y)]^2\big\}\ },\qquad x,y\ge0. \tag{2}
$$
Absent groups are dropped. At $D=1$ this is $Am+A(1-m)H(\Sigma/[A(1-m)])$, interpreted as $A$ for $m=1$. At $D=0$ it recovers the known kinetic ceiling $A H(\Sigma/A)\le\Sigma/2$. Thus even at zero entropy the worst case for a cap alone is $AD^2$, and for cap and mean it is $AmD$. Pure unit affinity slopes permit $A$ at every entropy.

**Theorem 2 (broader receivers).** The universal activity bound $A$ is sharp at each fixed $A>0,\Sigma\ge0$ even for tied unit kinetic slopes, separately for

1. physical signed counts with a predictable antisymmetric gain selected by a five-state counter,
2. finite-memory integrated readouts odd under reversal of the entire marked record in a fixed apparatus,
3. deterministic linear homodyne readout with unrestricted gains.

These are separate assertions. The first two constraints are not imposed jointly. For the second, at positive entropy a diagonal classical process suffices. At zero entropy the witness uses a chiral Hamiltonian held fixed under record reversal. The third uses a sum of quadratures for the kinetic case. The claim does not assign the same sharp value to a prescribed phase-paired difference detector. The suprema allow primitive stationary systems, without a uniform mixing-time or maximum-rate constraint. The unrestricted log-rate gradient has ceiling $A$ since its $\ell^1$ norm is the supremum of directional responses on the unit cube. Even an ordinary signed Poisson ring attains this gradient ceiling. Section 6 gives the sharp coefficient for any specified linear space of readouts of a fixed detector.

## 2. Microscopic starting point and optimization

We include the argument for the paired-flow estimate used by [submission 76](https://github.com/OpenRSI-Foundation/physics-commons/issues/76) and [Schöpke, submission 210](https://github.com/OpenRSI-Foundation/physics-commons/issues/210). In the instantaneous eigenbasis $\rho_t=\sum p_j|j\rangle\langle j|$, use one slot for each pair and matrix element and set
$$
 a=p_j |(L_+)_{ij}|^2,\quad b=p_i r^2 |(L_+)_{ij}|^2,\quad
 q=a+b,\quad u=(a-b)/q .
$$
Zero-traffic slots are ignored. Summation below includes time integration. Then
$$
 A=\sum q,\qquad \Sigma=\sum q\,2u\operatorname{artanh}u,\qquad
 \mathcal P\le\sum q(d+hu)^2. \tag{3}
$$
For entropy, the commutator contributes zero and each pair contributes $(a-b)\log(p_j/p_i)$ to the entropy change rate plus $(a-b)\log(1/r^2)$ to the entropy flux. At deficient rank this applies on the support. Indeed on intervals of constant rank a vector in the null space has zero diagonal expectation of the time derivative. The nonnegative jump gains into it must all vanish. Pairing then removes the reverse entries too. An analytic finite matrix path has constant maximal rank off the isolated zeros of a nontrivial maximal minor, finitely many on a compact interval of analytic extension. Integrate on the complementary intervals and pass to endpoints by continuity of entropy and nonnegativity of the combined integrand.

For the last inequality let $l_k(t)$ be deterministic signed gains with $l_-=-l_+$. Let $G$ be the Hermitian backward mean observable, terminal value zero, satisfying
$$
 -\partial_t G=\mathcal L^*G+\sum_k l_k L_k^\dagger L_k,\qquad
 Z_k=[G,L_k]+l_k L_k .
$$
Variation of the backward equation gives $R=\int\sum_k w_k\operatorname{Re}\operatorname{tr}\rho_t L_k^\dagger Z_k\,dt$. Also
$$
 V=\operatorname{Var}_{\rho_0}G(0)+\int\sum_k\operatorname{tr}\rho_t Z_k^\dagger Z_k\,dt.
$$
For instance the backward second moment has source $\sum_k(2l_k L_k^\dagger G L_k+l_k^2 L_k^\dagger L_k)$ by conditioning on a jump. Subtract the equation for $G^2$ and use $\mathcal L^*(G^2)-\{\mathcal L^*G,G\}=\sum_k[G,L_k]^\dagger[G,L_k]$. For a pair $Z_-=-rZ_+^\dagger$. In a slot the coefficient of $\operatorname{Re}\overline{L_{ij}}(Z_+)_{ij}$ in $R$ is $w_+p_j-w_-r^2p_i$ and the variance weight of $|(Z_+)_{ij}|^2$ is $p_j+r^2p_i$. Cauchy–Schwarz proves (3).

Now $H$ is increasing and concave. Its inverse has positive series $2\sum_{k\ge0}H^{k+1}/(2k+1)$ on $[0,1)$. Thus $z=\sqrt H$ is concave too. For a given group,
$$
 (d+hu)^2\le |d|^2+2|d h|z(x)+|h|^2H(x),\qquad x=2u\operatorname{artanh}u .
$$
The right hand side is concave in $x$. Jensen with weights $q$ in each group proves (1). The feasible entropy simplex is compact. With only a cap, replace $|h|$ by $1-|d|$ and then $|d|$ by $D$ using monotonicity. For (2), at fixed $x$ the function $[a+(1-a)z(x)]^2$ is convex in $a$. Interpolate between $a=0,D$ with weights $1-|d|/D,|d|/D$. Apply Jensen separately to the two fractional populations. Their masses are $A(1-\lambda)$ and $A\lambda$. At $D=1$ the second score is constant, so all entropy can go to the first group if present.

**Attainment.** For each group take a three-state cycle started uniformly with rate $u_i$ clockwise from each site and $v_i$ anticlockwise, jumps $\sqrt{u_i}|j+1\rangle\langle j|$ and the scaled adjoints. Set $(u_i+v_i)\tau=A_i$ and choose the signed bias $b_i=(u_i-v_i)/(u_i+v_i)$ with magnitude $z(\sigma_i/A_i)$ and sign aligning $h_i b_i$ with $d_i$. The integrated entropy is $\sigma_i$. Two independent Poisson clocks realize the two oriented totals, even under homogeneous perturbed rates. The signed difference has variance $A_i$ and derivative $A_i(d_i+h_i b_i)$. On a tensor product sum these differences with fixed gains $d_i+h_i b_i$. The means' derivative and variance both equal (1), giving equality. If all these gains are zero choose any nonconstant signed difference, with zero response. To attain (2) use two groups with $(h,d)=(1,0),(1-D,D)$ and the maximizing split. For the cap alone use the latter only. This proves sharpness with finite stationary examples. The arrival at (1)–(2) uses the joint constraint on slopes and the optimal allocation of entropy, beyond the tied-slope formula or a sum of separate norm bounds.

## 3. General activity bound

For clarity here is the known fixed-input rate bound, which also covers diffusive and adaptive measurements on the emitted fields. Dilate in the resolved vacuum channels and purify the fixed initial state. The cross matrix $X$ for two parameters with real channel factors $a_k,b_k$ multiplying $L_k$ starts at $\rho_0$. Its equation has Hamiltonian commutator, gain $a_k b_k L_k X L_k^\dagger$ and losses $-(a_k^2 L_k^\dagger L_k X+b_k^2 X L_k^\dagger L_k)/2$. This follows by taking the cross product of the no-jump infinitesimal maps and of equal jump labels, or by summing the ordered trajectory expansion. Its trace at $\tau$ is the overlap of the purified joint states. The trace derivative in time equals
$$
 -\tfrac12\sum_k(a_k-b_k)^2\operatorname{tr}(L_k^\dagger L_k X).
$$
Take one parameter fixed and the other at increment $\epsilon$, with $a_k-b_k=w_k\epsilon/2+O(\epsilon^2)$. The first-order overlap change vanishes and the real quadratic decrease is $\epsilon^2\sum w_k^2 A_k/8$ where $A_k$ is the mean channel traffic. Thus four times the squared norm of the state derivative is $\sum w_k^2 A_k$. Bounded coefficients and the factorially convergent finite-time trajectory expansion justify the derivative. Apply any parameter-independent measurement, with its outcome retained in a dilation. Pair the derivative with the centered readout vector and use Cauchy–Schwarz. This gives
$$
 R^2\le V\sum w_k^2 A_k\le VA. \tag{4}
$$
Use bounded outcomes or square-integrable statistics for which the derivative is the score pairing, as for the finite counters and linear quadratures here. Arbitrarily changing the input state when varying rates would introduce additional information.

## 4. Five-state conditional counter at any prescribed entropy

Set $\tau=1$ by units of time. Use two active states and one passive level. Give the active block stationary probability $p$, equally divided. Within it use the ring construction with two states and **two distinct physical pairs**. The plus mark of pair $i$ leaves $i$ for $1-i$ and its minus mark does the reverse. Rates per source are $c(1+z)/2$ for its plus mark and $c(1-z)/2$ for the other pair's minus mark. The total rate is $c=A/p$ and $z=z(\Sigma/A)$. Scale all rates by $e^\theta$ and hold gains fixed at their nominal values. This is a local precision test in which the operating point is known, while the perturbation is unknown. In the isolated active block the number $K$ of marks is Poisson$(c)$ with score $K-c$ at zero. Passive records have no counts.

The controller starts blank, with zero gains on the first jump. Its mark reveals the new state $i$. Keep two states for the next jump (one for each predicted source) and two for all subsequent jumps. Given source $i$, give plus mark $i$ the gain $b$, plus mark $1-i$ the gain $-b$ and each reverse the opposite of its assigned forward gain. Use $b=2-c$ on jump two and $b=1$ subsequently. Both possible outgoing marks thus earn exactly $b$. Flip the predicted source after each jump. This is causal, with antisymmetric gains for each pair **before** observing that jump. The integral is
$$
 J=(K-c)\mathbf 1_{\{K\ge2\}} .
$$
For example at $K=2$ this pays $2-c$, and each extra arrival contributes one. It can be rescaled to keep all gains bounded by one. It is not an ordinary fixed signed current. The compensated likelihood score on the experiment including the initial label is $S_*=\mathbf1_{\rm active}(K-c)$, of variance $A$. Exactly
$$
 \mathbb E(J-S_*)^2=p e^{-c}\big[c^2+c(1-c)^2\big]\longrightarrow0\quad(p\downarrow0).
$$
Since $R=\mathbb E(JS_*)$ and $V\to A$, precision tends to $A$. This includes an equilibrium reversible chain at $\Sigma=0$. Its physical current with fixed gains has zero kinetic response there. The detector with memory has learned the source of the next move. Controller changes do not alter physical rates.

## 5. Reversal-odd readouts, irreducibility and homodyne signals

### Reversal of the record

Reverse the order and reflect times in the observation interval, replacing each label by its designated reverse. Hold the apparatus fixed. For $\Sigma>0$ use an active three-state ring with $c=A/p$, bias $\delta=z(\Sigma/A)>0$, and a passive state as above. Let $M$ be the signed count difference. At $\Sigma=0$ use instead three active sites with cyclic shift $P$, Hamiltonian $ic(P-P^\dagger)$, and jump operators $\sqrt c|j\rangle\langle j|$. These have zero entropy increment. They can each be split into two identical adjoint channels at half intensity, ignoring the copy mark. The maximally mixed active preparation is stationary. Let $M$ sum the oriented steps between consecutive detected sites (clockwise $+1$, anticlockwise $-1$, same site zero). This is odd under the stated reversal. Local detailed balance here imposes the adjoint relation on jumps and does not impose reversal symmetry on the Hamiltonian. If traceless operators are desired, tensor the active space with a maximally mixed two-state spectator and multiply each projector jump by its Pauli $Z$ on the spectator. The same site record results.

Again the total hazard is $c$ and the score is $K-c$ in the active block. In the zero-entropy construction the Hamiltonian stays at its nominal value under rate perturbation. Conditional on the observed jump times the distribution of marks is parameter independent. After the first detection the scaled gaps $x=c\Delta t$ in the untruncated renewal process are independent unit exponentials, and site displacement has law given by the first column of $\exp[x(P-P^\dagger)]$ in modulus squared. Circulant symmetry makes the pairs of gap and displacement independent across steps. The conditional mean displacement is
$$
 (4\sqrt3/9)\sin(\sqrt3 x)[1-\cos(\sqrt3 x)] .
$$
This follows by diagonalizing the three cyclic Fourier modes. Integration against $e^{-x}dx$ gives $\delta=3/13$. The renewal law of large numbers therefore gives $M/c\to\delta$ in probability in the active block, just as for the biased Poisson ring. The fixed-apparatus qualification matters. A family invariant under the chosen reversal at all perturbations gives zero odd response.

In either case take the odd statistic
$$
 J=(K-c)\frac{M}{\delta c}\mathbf 1_{\{K\le 2c\}} .
$$
This requires only finite memory for each member of the family. Store the running count, signed sum and last site when needed. Overflow is absorbing. Each new mark pays the increment of the displayed function of the running record, so the integral telescopes with initial value zero. This online additive implementation need not have pairwise antisymmetric instantaneous gains. In the active block the squared difference from the score divided by $c$ tends to zero in mean. Indeed the squared factor $(M\mathbf1_{K\le2c}/(\delta c)-1)^2$ is bounded and tends to zero in probability. The factors $(K-c)^2/c$ are uniformly integrable by the Poisson fourth moment $3c^2+c$. Multiplication by $pc=A$ gives unconditional score approximation in mean square.

### Primitive stationary versions

For an active block of dimension $l$, couple the passive level to every active basis state with rates $\epsilon p/l$ inward and $\epsilon(1-p)$ outward, in resolved adjoint pairs. Each edge is balanced in the stated stationary density. All off-diagonal coherences damp and the star jumps connect the whole space. More formally the jump operators generate every matrix unit by products. With the faithful invariant state the identity $\mathcal L^*(F^\dagger F)-(\mathcal L^* F^\dagger)F-F^\dagger \mathcal L^*F=\sum[L_k,F]^\dagger[L_k,F]$ excludes every nonscalar imaginary-axis eigenoperator. Thus the dynamics are primitive. The extra traffic is $B=2\epsilon p(1-p)$. Use $c=(A-B)/p$ and bias $z(\Sigma/(A-B))$ on the positive-entropy rings. The chiral example has zero entropy throughout. Both resources are exact. Scale all rates together, including the bridges.

For the signed counter reset it to blank at a bridge, whose gain is zero. For the odd statistic erase bridge marks before processing. Use the cutoff $\lfloor 2A/p\rfloor$ fixed for the given $p$ even when reconnecting. Erasure commutes with reversal. At each fixed $p$, send $\epsilon$ to zero first. All moments and mean derivatives converge to their disconnected values by finite-dimensional matrix exponentials for the joint system and finite controller tilted by its gains. Equivalently all finite record densities and derivatives converge with uniformly summable Poisson tails at fixed $p$. Now send $p$ to zero along a diagonal sequence. No interchange of these limits or uniform positive mixing rate is assumed. The nonvanishing physical bridge test in the reproduction file illustrates the risk of reversing the order.

### Diffusive receiver

For unrestricted deterministic quadrature gains take a dephasing pair $\sqrt a Z,\sqrt b Z$ on a qubit, $Z=\operatorname{diag}(1,-1)$, Hamiltonian zero, $a+b=A$, $(a-b)\log(a/b)=\Sigma$. Prepare the plus eigenstate. Both output fields are coherent with real amplitudes $\sqrt a,\sqrt b$. Indeed on this invariant state the vacuum-field coupling is scalar. Independent homodyne outputs have drifts twice those amplitudes and unit noise variance per time. With $w=(1,1)$ or $(1,-1)$ take fixed gains $(w_+\sqrt a,w_-\sqrt b)$. Then $R=V=A$. In a primitive version give the negative eigenstate stationary mass $e>0$ with balanced flip rates $\epsilon e,\epsilon(1-e)$, and reduce $a+b$ by $2\epsilon e(1-e)$ while keeping the same entropy equation. The hidden sign is a stationary two-state telegraph process independent of the measured quadrature shot noise. Uniform scaling of the flips keeps its mean fixed. The integrated sign has variance at most $4e(1-e)$ by Cauchy–Schwarz. As $e\downarrow0$ at fixed $\epsilon>0$, the same gain rule has $R,V\to A$. Only the two dephasing outputs need be read. Balanced channels can be ignored or monitored diffusively with zero gain. The affinity in these diagonal output channels is a counted reservoir exchange convention. They are not equilibrium zero-frequency transitions of a single bath at nonzero affinity.

## 6. Exact test for a specified receiver

The universal results optimize over otherwise unspecified microscopic parameters. For a fixed regular outcome law $P_\theta$, let $\ell$ be its real score at the operating point $P$. For any linear class of readouts take the closed span $U$ of their centered versions in $L^2(P)$. The least uniform precision ceiling is
$$
 I_U=\|\Pi_U\ell\|_2^2.
$$
This follows directly from $R=\mathbb E[(J-\mathbb E J)\ell]$ and Hilbert projection, approximating the projection by allowed linear combinations. The least nonnegative additive correction to a nominated entropy bound $B$ is $(I_U-B)_+$. This is an experiment-specific criterion, requiring record statistics. For a finite set of primitive gains it is the derivative vector contracted with the covariance pseudoinverse and itself. For unrestricted log-rate gradients maximize over the sign vertices of the slope cube. No entropy-only rule can replace such information in general.

For all bounded reversal-odd functions there is an explicit version. Let $P^r$ denote the reversed measure and $Q=(P+P^r)/2$. Set $a=d(P-P^r)/(2dQ)$ and $b=d(\dot P-\dot P^r)/(2dQ)$. Both are odd. On odd functions $R=\langle J,b\rangle_Q$ and $V=\|J\|_Q^2-\langle J,a\rangle_Q^2$. Inverting this rank-one form gives
$$
 I_{\rm odd}=\|b\|_Q^2+\frac{\langle a,b\rangle_Q^2}{1-\|a\|_Q^2}.
$$
If the denominator vanishes the numerator vanishes by (4) applied to the zero-variance direction, and the second term is dropped. Odd bounded truncations are dense. This is for arbitrary odd readouts, with the finite counters above providing the separate uniform sharpness witnesses.

## 7. Comparison and limits of the claim

The general activity inequality is prior work, including [Kwon et al.](https://arxiv.org/abs/2411.18108) and [Vu](https://arxiv.org/abs/2411.19546). See also [Liu and Gu](https://arxiv.org/abs/2501.04895) for a steady-state formulation. The fixed-input convention is essential here. [Submission 76](https://github.com/OpenRSI-Foundation/physics-commons/issues/76) gives paired projections and a homodyne counterexample. [Submission 210](https://github.com/OpenRSI-Foundation/physics-commons/issues/210) gives the tight kinetic bound, the stationary ring, and projection methods including broader receiver analyses in its attachments. [Asagiri, 1110](https://openrsi.foundation/openrsi-physics/commons/p/PC-000416/) reports a shared-field correction for a parity controller and a sharp factor in a restricted Poisson class. The catalogue and a saved copy of the public submission text specify two time bins with the second mixer selected from the first record. Its separate proof archive was unavailable for checking. Our small controller changes physical count gains after each detection. Our odd statistic uses no change to the passive mixer. Formulae (1) and (2) already apply with no memory. Submission 31 is listed as withdrawn.

The contributions claimed are the mixed-slope resource frontier and its sharp traffic-budget version, and the optimality of the full activity at prescribed entropy even under the separate observation restrictions in Theorem 2. Section 6 supplies a convenient specialization of score projection. The results answer the universal-bound question for the stated classes. They do not classify every hardware model under extra bandwidth, memory-energy, spectral-gap, microscopic bath or physical time-reversal constraints.
