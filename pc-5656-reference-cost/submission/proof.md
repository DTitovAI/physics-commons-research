# Phase-referenced pulse tomography with a quantum reference: exact visibility and the cost of weak light

Denis Titov · Independent researcher · [PC-5656](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5656)

## 1. Model and results

Choose $m\ge1$ orthonormal pulse modes in a detected band, for instance orthogonal wave packets in one filtered harmonic band. Match a separate reference port to a mode of that band. Use calibrated, lossless, passive mode mixing on these $m+1$ ports and photon-number resolving detection. One preparation gives one draw of a setting and a photon-count vector, including the all-zero event. Each shot can depend on phase. Reconstructing a density matrix requires many independent preparations. A balanced mixing of just one signal mode $b$ and the reference $c$ with phase $\theta$, for example, gives a difference count of mean $2\operatorname{Re}(e^{i\theta}\langle b^\dagger\rangle\langle c\rangle)$ in the transmitted product state. Higher coherences can be visible without a mean field.

The unknown state $\rho$ is supported on at most $N\ge1$ total photons in the $m$ modes, dimension $D=\binom{m+N}{N}$. The receiver has common known signal transmission $0<\eta\le1$ with vacuum loss. The independent reference has loss, gain randomness and phase noise included in its calibrated received density $\sigma$. A common detector efficiency can be moved to the input since passive mixing commutes with equal attenuation by vacuum. Counts need only be resolved up to the largest total sector used, with a flag for overflow in the finite-sector protocol. A concrete choice of modes is a set of disjoint normalized spectral bins in the band, with a copy of the first bin in a second spatial port for the reference. Arbitrary phase-stable mode mixing is an assumption, including frequency conversion if needed. Assume mode matching, no unmodeled background and no inter-shot memory. The phase is relative to the preparation, with no extra optical phase reference. The stated results are theoretical, without a hardware demonstration.

* For any calibrated $\sigma$, tomography is possible exactly when each number difference $1,\ldots,N$ occurs in a nonzero matrix element of $\sigma$.
* For a coherent reference of received mean $0<F\le1$, with independent phase errors of known harmonics $v_d=|\mathbb E e^{id\phi}|>0$, define
$$
 B_{\rm coh}=\min_{1\le d\le N} v_d^2 F^d,\qquad
 B_{\rm av}= F\min_{1\le d\le N} v_d^2 .
$$
With $M$ shots the minimax expected **squared trace distance** for the coherent reference is of order
$$
 \min\{1,(M B_{\rm coh})^{-1}\}.                              \tag{1}
$$
With only a received mean budget $F$ per shot, optimized over independent single-mode references subject to the same phase errors, replace $B_{\rm coh}$ by $B_{\rm av}$. An unflagged mixture of coherent light and vacuum suffices. Constants can depend on $m,N,\eta$, not on $F,v_d,M$. For fixed nonzero visibilities and $N>1$ this changes the fixed-accuracy cost from order $F^{-N}$ to $F^{-1}$. The two designs have different peak intensities.
* For genuinely weak unknown signals of mean at most $\mu$, §5 gives matching coherent-reference bounds at resolution proportional to $\sqrt\mu$. It also explains when reporting vacuum already suffices.

The lower bounds even permit arbitrary total-number conserving readouts of one signal and its independent reference on each shot, with classical adaptation of measurements. They assume a separate number restriction per shot. No cross-shot coherent storage, access to the phase errors, extra reference, correlated preparation with the signal, or side information revealing the unobserved reference component is included. For the mean-budget result the received mean is bounded on each preparation law before the independent phase error, which acts only on the reference. Only that budget is optimized, not the cost of creating pulses or of switching measurement settings.

## 2. What one pulse reveals

Write $|u|$ for the total photon count in a multi-index. Let $\tau=\mathcal L_\eta(\rho)$ denote the attenuated signal. Passive mixing and number detection see only the total-number blocks of $\tau\otimes\sigma$. For total $s$, let $X_s$ be the unnormalized block on $\operatorname{Sym}^s(\mathbb C^{m+1})$, of dimension $D_s=\binom{s+m}{m}$. Then
$$
 (X_s)_{(u,s-|u|),(w,s-|w|)}
 =\tau_{uw}\,\sigma_{s-|u|,s-|w|}.                           \tag{2}
$$
A negative index means absence. Operationally a common phase averaging of the joint input realizes exactly this block decomposition. Each resolved probability includes its sector probability $P_s=\operatorname{tr} X_s$.

Here is a single random setting scheme for all sectors. Draw $U$ from normalized Haar measure on $U(m+1)$. Compute $U=V^\dagger\operatorname{diag}(e^{i\theta_j})V$. Apply $V$ to the modes and register counts $k$. If $\sum k_j=s$, return $Z_s=e^{i\sum k_j\theta_j}$, otherwise zero. With $R_s(U)=\operatorname{Sym}^s U$,
$$
 \mathbb E[Z_s\mid U]=\operatorname{tr}(X_s R_s(U)),\quad
 \widehat X_{s,ij}=D_s Z_s\overline{R_s(U)_{ji}},\quad
 \mathbb E\widehat X_{s,ij}=X_{s,ij},\quad
 \mathbb E|\widehat X_{s,ij}|^2\le D_s^2P_s.                  \tag{3}
$$
The expectation follows by matrix-element orthogonality. Indeed independent mode phases separate the one-dimensional occupation lines. Commuting with all mode rotations also requires a diagonal operator to have equal entries along every one-photon move, by differentiating a two-mode rotation. The occupation graph is connected. Thus the commutant is scalar, and the Haar average of conjugates of any matrix is its trace times identity divided by $D_s$. Applying this to matrix units proves (3). If finitely many settings are needed, for the finitely many sectors used take a convex combination integrating all real and imaginary coefficient products in this argument. It exists by compactness and finite-dimensional convexity. The second moment bound still holds. The protocol differs from measuring a field quadrature in the infinite-reference limit.

Use a sector with nonzero divisor in (2) for each pair $u,w$. For equal total photon numbers any nonzero reference population suffices. For $|u|\ne|w|$ such a sector exists precisely when the reference has the complementary coherence. Signal loss sends
$$
 \tau_{uw}=\eta^{(|u|+|w|)/2}
 \sum_{\ell\ge0}(1-\eta)^{|\ell|}
 \sqrt{\binom{u+\ell}{\ell}\binom{w+\ell}{\ell}}\,
 \rho_{u+\ell,w+\ell},                                      \tag{4}
$$
with multi-index binomials and terms outside the cutoff removed. This follows by expanding a beam splitter into signal and lost photons. The map is triangular with nonzero diagonal. Its inverse on the cutoff is the same polynomial formula with transmissivity $1/\eta$: the composition rule follows by binomial summation or polynomial continuation of cascaded attenuation. Conversely if difference $d$ is missing, opposite superpositions of vacuum and $d$ photons in one signal mode give identical data, since loss preserves number differences. Loss of the whole signal likewise prevents reconstruction. This proves the exact criterion.

One can also use all sectors for identifiability on the unrestricted trace-class space, requiring all positive differences. After reconstructing $\tau$ entrywise, its Weyl characteristic function satisfies $\chi_\tau(z)=e^{-(1-\eta)\|z\|^2/2}\chi_\rho(\sqrt{\eta}z)$ by the vacuum beam splitter. The Weyl transform is injective, for instance by Fourier inversion of the position kernel in center and difference coordinates on Hilbert–Schmidt operators. The finite-sample claims below are on the cutoff only.

## 3. Quantitative inversion and two protocols

Average (3) over $M$ shots, divide by the chosen reference element and Hermitize. For Hermitian $Y$ on the cutoff,
$$
 \|\mathcal L_{1/\eta}(Y)\|_1\le (2/\eta-1)^N\|Y\|_1 .
$$
In (4) take the absolute values of the scalar coefficients of the lost-photon Kraus terms. The sum of these positive maps has adjoint on identity diagonal with entries $(\eta^{-1}+|1-\eta^{-1}|)^{|u|}$ by the binomial theorem. Decompose $Y$ into positive and negative parts to obtain the inequality. Project the inverted matrix onto the density matrices in Hilbert–Schmidt norm, which cannot increase that norm of the error. With $D_{\rm tr}=\|\cdot\|_1/2$ this gives
$$
 \mathbb E D_{\rm tr}^2(\widehat\rho,\rho)
 \le \min\left\{1,\frac{D^2(2/\eta-1)^{2N}}{4M}
       \sum_{u,w}\frac{D_{s(u,w)}^2 P_{s(u,w)}}
       {|\sigma_{s(u,w)-|u|,s(u,w)-|w|}|^2}\right\}.           \tag{5}
$$
Indeed the trace norm costs at most $\sqrt D$ times the Hilbert–Schmidt norm both after projection and before loss inversion. Correlation of different entries from a single shot does not affect the sum of squared errors. For calibration error $\Delta$ in a divisor, using a calibrated value $\sigma'$ with $|\sigma'-\sigma|\le\Delta$ adds at most $\Delta^2/|\sigma'|^2$ per entry to the pre-inversion mean squared error with variance computed using $\sigma'$. Here $|\tau_{uw}|\le1$. This does not cover an unknown interferometer.

**Same weak coherent pulse on every shot.** With a fixed coherent amplitude before phase jitter, received populations are $p_j=e^{-F}F^j/j!$ and $|\sigma_{ij}|=v_{|i-j|}\sqrt{p_i p_j}$, $v_0=1$. For independent phase errors this remains true with $F$ the received intensity after calibrated reference attenuation $\eta_R$, so the required incident mean is $F/\eta_R$. Choose $s=\max(|u|,|w|)$, giving $|\sigma_{0d}|^2\ge e^{-2}v_d^2 F^d/d!$ with $d=||u|-|w||$. Using $P_s\le1$ proves the upper bound of (1). For wrapped Gaussian noise of variance parameter $z^2$, $v_d^2=e^{-d^2 z^2}$. Uniform phase noise prevents full tomography.

**Intermittent coherent reference.** Independently on each shot prepare vacuum with probability $1-F$ or a coherent pulse of received mean one with probability $F$. Apply the same phase noise. Leave the branch unobserved. Use only total count $s=N+1$ for every entry. Both reference indices in (2) are at least one. Thus
$$
 |\sigma_{ij}|^2=F^2 e^{-2}v_{|i-j|}^2/(i!j!),\quad P_{N+1}\le F .
$$
The probability bound holds because the signal cutoff forbids this count on the vacuum branch. Counts outside that sector still count toward the total shot cost, with zero estimator. Formula (5) proves the order $1/(M B_{\rm av})$. It is essential to use the rare-event variance in (3). The same incident mean is used as above, but the nonzero pulse has incident mean $1/\eta_R$. This protocol does not improve the price of identical weak pulses under a per-pulse peak constraint.

## 4. Why even a different number-conserving detector cannot remove this cost

Fix $1\le d\le N$ and use one signal mode. On vacuum and $d$ photons take two states with diagonal $(1-z,z)$ and real off-diagonal $\pm x$, $0<x\le\sqrt{z(1-z)}$, $0<z\le1/2$. Their trace distance is $2x$. After attenuation the endpoint populations are $A=1-z+z(1-\eta)^d$, $B=z\eta^d$. The intermediate populations coincide. For reference populations $p_i$ and error harmonics $v_d$, the opposite signs in total sector $s\ge d$ occur in a two-dimensional block
$$
 \begin{pmatrix}a_s&\pm c_s\\ \pm\bar c_s&b_s\end{pmatrix},
\quad
 a_s=A p_s,\quad b_s=B p_{s-d},\quad
 |c_s|^2\le x^2\eta^d v_d^2 p_s p_{s-d}.
$$
This uses positivity of the received reference before phase averaging, allowing a mixed or nonclassical reference. All other entries of the twirled states are identical and uncoupled to those blocks.

The root fidelity $f=\|\sqrt{\rho_+}\sqrt{\rho_-}\|_1$ of the twirled outputs adds over these blocks. Each block contributes $\sqrt{(a_s+b_s)^2-4|c_s|^2}$ by the trace and determinant of the product. Hence, omitting zero denominators,
$$
 1-f\le\sum_{s\ge d}\frac{4|c_s|^2}{a_s+b_s}
 \le 4x^2 v_d^2\min\left\{\frac{\sum_{s\ge d}p_s}{z},
                                  \frac{\eta^d}{1-z}\right\}.       \tag{6}
$$
Any allowed measurement has classical affinity at least $f$ by Cauchy–Schwarz on each effect and the polar decomposition. For adaptive readout multiply the conditional lower bounds by summing over the last outcome, then repeat. If $1-f\le r$ at each shot, transcript affinity is at least $(1-r)^M$ for $r\le1$. Classical total variation is at most $\sqrt{1-\mathrm{affinity}^2}$ by Cauchy–Schwarz, hence at most $1/2$ when $Mr\le1/8$. Deciding by the nearest hypothesis then gives worst-case squared trace-distance risk at least $x^2/4$, since a wrong decision costs distance at least $x$.

For $z=1/2$, (6) gives $r\le8x^2v_d^2\Pr\{S_{\rm ref}\ge d\}$. The coherent tail is at most $F^d/d!$ by its factorial moment. Any reference of received mean at most $F$ has tail at most $F/d$. In either case choose $d$ minimizing the corresponding $B_{\rm coh}$ or $B_{\rm av}$ and set $x^2=\min\{1/4,1/(64M B_{\rm relevant})\}$. This proves the two lower orders. The second bound in (6) also enforces an $\eta^{-d}$ cost for fixed accuracy on this pair. We do not claim the optimal joint exponent of signal loss for full tomography.

## 5. When the unknown signal is also weak

Let $\operatorname{tr}(\rho N_{\rm sig})\le\mu\le1/2$. Estimating vacuum without data gives squared trace distance at most $\mu$, by projecting a purification. Fix a desired root mean squared distance $\epsilon\sqrt{\mu}$ with $0<\epsilon<1/(5\sqrt N)$. For the identical coherent protocol and sufficiently small $\mu$ (depending only on $m,N,\eta,\epsilon$), the necessary and sufficient number of shots, up to factors depending on those four quantities, is
$$
 \max_{1\le d\le N} v_d^{-2}\max\{\mu^{-1},F^{-d}\}.              \tag{7}
$$
For the lower bound choose $z=\mu/d$, $x^2=z/4$ in (6). The two states obey the budget. The deficit is at most $v_d^2\min(F^d/d!,2\eta^d\mu/d)$. If its product with $M$ is at most $1/8$, the risk lower bound is $\mu/(16d)>\epsilon^2\mu$. This proves necessity for every $d$.

For sufficiency write the signal in vacuum and nonvacuum blocks. The nonvacuum diagonal block is positive with trace at most $\mu$. Ignore it, replace the vacuum population by one, and estimate just each vacuum-to-$u$ coherence, $d=|u|>0$, from total count $d$. After dividing by $\eta^{d/2}$ the bias from the omitted block is at most $\eta^{-d/2}\mu$ because its attenuated trace is at most $\mu$ and the vacuum cross terms attenuate exactly by $\eta^{d/2}$. Now $P_d\le p_d+\mu$ by separating vacuum from nonvacuum in the transmitted signal number. The resulting entry variance is bounded by
$$
 \frac{D_d^2(p_d+\mu)}{M\eta^d v_d^2 p_0 p_d}
 \le \frac{C_{m,N}(1+\mu F^{-d})}{M\eta^d v_d^2}.
$$
Fill the conjugate entries and project as in §3. The resulting squared risk is at most a constant depending on $m,N,\eta$ times $\mu^2+M^{-1}\max_d v_d^{-2}(1+\mu F^{-d})$, proving (7). This is a relative weak-signal target, not a fixed absolute resolution as the signal disappears.

## 6. Interpretation and limitations

For two allowed total photons and negligible phase noise, replacing identical reference pulses by the intermittent design changes the fixed-accuracy weak-reference cost from inverse square to inverse first power. In contrast, the order for a single-photon cutoff does not change. At small $\eta_R$, delivering the unit-mean bright component can be impractical. Nonzero unmodeled background in sector $N+1$ can destroy the variance improvement. Without a hard cutoff and with signal weight $t_N$ above it, replacing the input by its normalized truncation changes any probability by at most $\sqrt{t_N}$ by purification. This alone does not preserve the rate for the intermittent design. The position of the cutoff and any higher-sector contamination must therefore be controlled experimentally.

This uses a total-count detector and a stochastic reference design. Our [earlier solution #335](https://github.com/OpenRSI-Foundation/physics-commons/issues/335) used a binary detector with a continuously displaced, randomly scaled reference and gave a different inversion criterion. Here the absolute cost and the reference optimization exploit photon-number resolution. See the [comparisons and checks](../review.md).
