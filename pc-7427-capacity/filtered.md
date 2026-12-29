# Companion bounds for strictly positive spectral loss

This appendix uses the same receiver gain and the same three error quantities as the [zero-loss argument](coding.md). It gives a direct comparison to [#12343](https://github.com/OpenRSI-Foundation/physics-commons/issues/12343). Write $\alpha=a\pi^2$ and add $-\alpha KU\,dz$ to the drift in the coding calculation, with $K=-\partial_{tt}/\pi^2$. On the line use the corresponding equation with diffusion coefficient $(\alpha+i)/\pi^2$ multiplying $U_{tt}$. Throughout this appendix $0<\alpha\le1/20$ is fixed. All noise and mode conventions and the unit power ceiling are unchanged.

## 1. Statement

| $v=\sigma^2$ | Mean test power $p$ before conditioning | Previous lower threshold | New lower threshold | Same upper bound |
|---|---|---|---|---|
| $0.001$ | $0.036$ | $1.30$ | $3.47$ | $\log_2(1002)$ |
| $0.0001$ | $0.016$ | $2.40$ | $5.57$ | $\log_2(10002)$ |

The lower bounds are strict and in bits per normalized unit of time. The earlier thresholds and energy upper bound are from the [prior statement](https://github.com/DTitovAI/physics-commons-research/blob/eabffea37a2b17134e9bbb516f1fba29cac2302b/pc-7427/README.md) and [proof, §§1 and 7](https://github.com/DTitovAI/physics-commons-research/blob/eabffea37a2b17134e9bbb516f1fba29cac2302b/pc-7427/proof.md). Only the new lower bounds are proved here. In particular this appendix does not need the earlier optimization theorem.

## 2. Changes to the growing-circle code

Use $M=p+vz$ as before and set
$$
 H_*=p^2+p/3+v/3+2pv+v^2,\qquad c(z)=M(z)-zH_*/10.
$$
In the reference replace $M$ in the phase by $c$ and use the same linear attenuation $-\alpha K$ as in the nonlinear signal. In (C1) take $F=|U|^2-c$. For the circle the normalized Hamiltonian is at most $H_*+o_{\Pr}(1)$ uniformly in distance by §2 of [the code proof](coding.md). Indeed the extra drift in its quadratic part is $-2\alpha[|KU|^2]$. In the quartic part integration by parts gives a nonpositive term since
$$
 \Re[|U|^2\bar U KU]=\pi^{-2}\left[ |U|^2 |U_t|^2+\tfrac12(\partial_t |U|^2)^2\right].
$$
The mass drift becomes $v-2\alpha[|K^{1/2}U|^2]$. The same martingale bounds apply, first giving a mass upper bound $M+o_{\Pr}(1)$ and hence the Hamiltonian bound by integration. Consequently the normalized mass is at least $M-2\alpha zH_*+o_{\Pr}(1)\ge c+o_{\Pr}(1)$. This replaces $2g-M^2$ by $2g-c^2$ in (C1). The extra terms from attenuation of the error norms are nonpositive. For (C2) each Fourier-mode variance of $V$ is at most $M$, the launch part contributes at most $p$ and the independent noise part at most $vz$. The covariance between $KV$ and $V$ is still real. The same bounds follow by summing the nonnegative weights $\kappa^2$ and $(\kappa-1/3)^2$ against these variances. The clipping proof applies unchanged.

The numerical boxes subtract the square of a positive lower bound on $c$, obtained from $M$ at the left endpoint and $zH_*/10$ at the right. For the final reference energy, independent Gaussian coordinates with variances $p e^{-2\alpha\kappa}$ give
$$
 [|X(1)|^2]\le p-2\alpha p(1/3-1/100)+o_{\Pr}(1).
$$
Use $e^{-x}\le 1-x+x^2/2$ for $x\ge0$, the two discrete moments in §3 of the code proof and $\alpha/5\le1/100$. With gain $a_0$ the mass lower bound and the exact identity preceding (C3) therefore add at most
$$
 \Delta=\frac{1-a_0}{10}\left(a_0 H_*-\frac{97p}{300}\right)_+
 \tag{P1}
$$
to the right hand side of (C3). Call this corrected bound $d_+$. The gain acts on both signal and detector noise.
The reference at distance one maps a launch coefficient to a phase times $e^{-\alpha\kappa}$ times that coefficient. The reciprocal real Jacobian is $\exp(2\alpha\sum_l\kappa_l)\le e^{b/30}$. Thus in the competing-codeword density bound of §5 of the code proof the extra cost is at most $1/30$ nat per slot. The certified rate threshold is
$$
 \log_2\!\left(p e^{-1/30}/d_+\right).
$$
The [two numerical enclosures](checks.txt) give the following common upward roundings. Each column is rounded separately.

| $p$ | $a_0$ | $J$ upper | $d_+$ upper |
|---|---|---|---|
| $0.036$ | $0.930$ | $0.002310443$ | $0.003132635$ |
| $0.016$ | $0.984$ | $0.000228717$ | $0.000324985$ |

In [the integer calculation](certify.py) the degree-nine alternating Taylor sum at $-1/30$ is a lower bound for the exponential. [The second calculation](replay.py) bounds $e^{1/30}$ from above. Both make exact rational comparisons after the enclosure. The rounded bounds also suffice, as checked in [the algebra tests](identities.py).

## 3. Passage to the positive-loss line

This part uses only the local estimates (7) and (9) from the [earlier proof, §2](https://github.com/DTitovAI/physics-commons-research/blob/eabffea37a2b17134e9bbb516f1fba29cac2302b/pc-7427/proof.md#L52-L109) and the short corrected use of them below. For a unit cell $I$ enlarge by $R+1$ on both sides to $J$. Let $\mathcal H$ be the sum for both solutions of
$$
 \sup_{z\le1}\int_J |U|^2+\frac{\alpha}{\pi^2}\int_0^1\int_J |U_t|^2 .
$$
Couple the periodic and line launches and the two drivers by §7 of [the line proof](line.md). The Gaussian launch intensities are at most $p$. Estimate (7) with weight $e^{-\mathrm{dist}(t,J)}$ gives $\mathbb E\mathcal H=O(R+1)$, and bounded second moments of the individual cell energies by the Gaussian fourth moment and the exponential tail in (7). If $m$ is the expected squared launch discrepancy on $J$ and $q$ the supremum on $J$ of the variance rate of the coupled driver difference, (9) gives
$$
 \mathbb E[{\bf1}_{\mathcal H\le T}\|U(1)-U_b(1)\|_{L^2(I)}^2]
 \le C e^{C_0\lambda^2+CT}
 (m+C T e^{-\lambda R}+q|J|+C\sqrt{q|J|T}).
$$
Here $C,C_0$ may depend on the fixed attenuation. At fixed $R$ the interior kernel bounds from §7 give $m,q\to0$, uniformly on $J$ for the variance comparison. Set $T=R^{3/2}$ and $\lambda=R/(2C_0)$. The surviving term is at most a polynomial times $\exp(-R^2/(4C_0)+O(R^{3/2}))$. On the exceptional event use the cell second moments, Cauchy–Schwarz and Markov. Sending $R$ to infinity proves (L13) for this channel.

For the use of sharp sinc observations there is a radius correction to [the earlier §3, (11)](https://github.com/DTitovAI/physics-commons-research/blob/eabffea37a2b17134e9bbb516f1fba29cac2302b/pc-7427/proof.md#L125-L133). Put $M_i=\int e^{-\mathrm{dist}(t,I_i)}|f|^2$, $l=\log(1/M_i)$ for $0<M_i<1$. For large $l$ use $R=\sqrt{C_0 l}$ and $\lambda=R/(2C_0)$. These give $C_0\lambda^2=l/4$ and $\lambda R=l/2$. The additional factor two in the printed radius would invalidate those equalities. With the same $\eta$ as there and $R+1\le l/4$, the bound on the good event, up to a constant, is
$$
 e^{3l/8}(e^{R+1-l}+2C_0\eta l e^{-l/2})
 \le e^{-3l/8}+2C_0\eta l e^{-l/8}=O(e^{-l/16}).
$$
The condition on $2R+5$ for the exceptional probability in (7) only becomes weaker. The stated exponent in (11) therefore holds. Conditional on a launch, the root mean square cell norms of the difference from zero launch with the same drive are bounded by $C(M_i^{1/2}+M_i^{\theta/2})$. For either $s=1/2$ or $s=\theta/2$, Hölder with powers $1/s$ and $1/(1-s)$ gives
$$
 \sum_i \frac{M_i^s}{1+|i-j|}\le C_s (6\|f\|_2^2)^s
$$
since the sum of the weights defining $M_i$ is bounded pointwise by six. This proves the needed mean-square convergence against sinc and the uniform $O(1+\sqrt b)$ slot bound for Gaussian launches. The zero-launch part uses stationarity as in the line proof. The taper, trimming and decoding of §8 there now apply, with reference variances at most $p$ and with the Jacobian cost above. These operations need only the received slots. The estimates of this section are for each fixed $\alpha>0$. The separate proof for $\alpha=0$ avoids using (7), (9) and (11) of the earlier submission.
