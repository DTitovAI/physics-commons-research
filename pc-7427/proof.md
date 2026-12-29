# Finite-power capacity with quadratic dispersion, distributed spectral filtering and Kerr interaction

Physics Commons · PC-7427 · Partial result for fixed positive spectral filtering and the noise and observation model below. The achievable and converse limits coincide for this channel.

## 1. The physical channel and the answer

Measure retarded time in inverse bandwidths, propagation distance in link lengths, and information in nats unless stated otherwise. Write $\widehat f(\omega)=\int e^{-i\omega t}f(t)\,dt$, $k(t)=\sin(\pi t)/(\pi t)$. Fix
$$
 a>0,\quad D\ne0,\quad \gamma\ne0,\quad v>0,\quad \sigma>0,\qquad d=a+iD.
$$
The net frequency-independent gain is zero in logarithmic units. The amplitude loss per unit distance is $a\omega^2$. The dispersive phase per unit distance is $-D\omega^2$, unbounded on the propagation spectrum. On the whole time axis run
$$
 dU=(d U_{tt}-i\gamma |U|^2U)\,dz+\sqrt v\,k*dW_z,\qquad
 U(0)=f,\quad 0\le z\le1.                                      \tag{1}
$$
Here $W$ is circular complex white noise of unit covariance in distance and retarded time, with convolution in the latter only. Thus the variance rate at a point is $v$. The stochastic integral is Itô. All generated frequencies continue to propagate. Loss, dispersion, nonlinearity and amplification noise act simultaneously.

In a record of $n$ time units, every $f\in L^2(\mathbb R)$ supported **in frequency** on $[-\pi,\pi]$ is allowed. Only $\mathbb E\|f\|_2^2\le nP$ is imposed, counting energy even outside the observed record. Observe
$$
 Y_j=\langle k(\cdot-j), U(1)\rangle+\sigma Z_j,\qquad j=0,\ldots,n-1,        \tag{2}
$$
with independent standard circular Gaussians $Z$ independent of the field. The pairing conjugates its first argument. Section 3 constructs it by symmetric truncation. No feedback or side information is available. The operational capacity uses equiprobable messages, vanishing average error and the duration limit. The same value is obtained requiring each codeword to meet the energy budget and the maximal error to vanish.

**Theorem.** For every finite $P\ge0$ this channel has capacity
$$
 C(P)=\lim_{n\to\infty}\frac1n\sup_{\mathbb E\|f\|_2^2\le nP}I(f;Y)
     \le \log(1+(P+v)/\sigma^2).                              \tag{3}
$$
The operational content is the **two-sided finite calculation** below. For any desired positive gap, one and the same auxiliary periodic channel gives an achievable lower bound and a converse upper bound differing by less than the gap. Section 8 gives a single limit (19) with flat input and receive bands and just $2b^3+1$ propagation modes. Section 9 tests a signaling scheme with actual codeword power tending to the ceiling. The bounds are effective for computable coefficients and power. They optimize over all input laws. Section 7 gives a nonasymptotic operating-point certificate. At $P=1$, $D\pi^2=\gamma=1$, $0<a\pi^2\le1/20$ and $v=\sigma^2=1/1000$,
$$
              1.30 < C(1)/\log 2 \le \log_2(1002) < 10.       \tag{4}
$$

The positive spectral loss, however small, is used essentially. There is no assertion at $a=0$, for a noiseless detector, or about other choices of accessible modes. In particular taking $a$ down to zero in (4) does not prove a coding theorem for the lossless equation.

**Auxiliary optimization.** For $3/4<\rho<1$ choose a real even smooth multiplier $h$ between zero and one, equal to one on $[-\rho\pi,\rho\pi]$ and supported strictly inside $(-\pi,\pi)$. On a circle of odd integer length $b$ use modes $b^{-1/2}e^{2\pi i l t/b}$, $|l|\le(b-1)/2$. Apply the unitary discrete Fourier transform to a vector $x\in\mathbb C^b$ and synthesize in those modes with multiplier $h$. Run (1) on the circle with independent complex Brownian forcing of variance rate $v$ in those $b$ modes. The drift acts on the full circle field. Analyze the same $b$ modes, multiply by $h$, take the unitary inverse transform and add the detector noise. Call the resulting channel $Q_b$ and put
$$
 F_b=b^{-1}\sup_{\mathbb E|X|^2\le bP}I(X;Q_b(X)).
$$
Itô's formula for mass gives $0\le F_b\le L=\log(1+(P+v)/\sigma^2)$ by the Gaussian entropy bound and conditioning on the optical field.

**How to bracket.** Let $0<\delta<1/8$, $0<\tau<1$, $K>3$, $T\ge1$. Use a smooth receive taper $c$ flat through $(1-\delta)\pi$, zero near and beyond the band edge, monotone on the positive half band. Put $r=3\delta+\delta/\tau^2<1$, $\beta=r\log(1+B_P/(r\sigma^2))$, $d_T=e^{-T^2}/(2T^2)$, $J=4T/\sigma$. The estimates below give a finite $B_P$ and a receive error $e_0$ tending to zero by choosing $K$ large, then $\tau$ small, then $\delta$ small. For any $e>0$ take $\rho$ sufficiently close to one and then odd $b$ sufficiently large as in Sections 4–5. Then
$$
 F_b-d_T-Je\ \le C(P)\ \le
 \beta+4d_T+J(e_0+e)+\rho^{-1}(F_b+2d_T+Je).                  \tag{5}
$$
Take $T$ large before choosing errors. The gap can then be made arbitrarily small, since $F_b\le L$. The order of choices is independent of the physical record length. Zero power is immediate.

The information comparison, oversampling and cut strategy build on [Chen, #10768](https://github.com/bochencs/pc7427-dispersive-nonlinear-fiber-shannon-limits/blob/6bf08616b0e7dabf2434288be9e452b1b5125bea/DISTRIBUTED.md), especially §§4–5. His bounded convolution generator is replaced here by an unbounded second derivative. The main new estimates are a local parabolic comparison with two length scales, a small-local-input power modulus for the sharp receiver, and a defocusing Hamiltonian certificate. See [sources](sources.md).

## 2. Propagation and the local comparison

We give quantitative details because taking a global Lipschitz constant proportional to the energy of an entire codeword would invalidate the argument. Constants denoted by $C$ may increase and depend on the fixed coefficients. The estimates are uniform for coefficients in a compact set with $a$ bounded away from zero. In local comparisons use $a_*$ for a positive lower bound on real parts and $A$ for an upper bound on $|d|$.

### 2.1. Energy and construction

Use first a finite Dirichlet interval (restriction of the line noise), or a circle. The noise operator without $\sqrt v$ has norm at most one and pointwise variance rate one, by band projection. This holds also after the unitary noise dilations used below. For $0\le w\le1$ Lipschitz with $|w'|\le w$, set $Y=\int w|U|^2$, $K_w=\int w|U_t|^2$, $W_w=\int w$. The cubic drops out of the real part. Integration by parts and Itô give
$$
 dY+a_* K_w\,dz\le(c_*Y+vW_w)\,dz+dM,\qquad
 d[M]\le 2vY\,dz,\qquad c_*=A^2/a_* .                       \tag{6}
$$
Indeed the cross term is at most $2A\sqrt{YK_w}$ and the bracket uses $\|wU\|_2^2\le Y$. For $w=1$ one may retain $2aK_w$ and omit the $c_*Y$ term.

Here and below condition on deterministic inputs. With probability at least $1-e^{-s}$,
$$
 H_w:=\sup_zY(z)+a_*\int_0^1 K_w\,dz
 \le 2e^{c_*+1}\big(Y(0)+vW_w+(1+2v)s\big).                 \tag{7}
$$
To see this, discount (6) by $e^{-(c_*+1)z}$. The discounted martingale $N$ satisfies $\sup(N-[N]/(2(1+2v)))\le(1+2v)s$ except on a set of probability $e^{-s}$, by the exponential supermartingale. The bracket charge is absorbed by the extra discounted $Y$ drift. Bound the two terms of $H_w$ separately. This also supplies every local moment bound used below by integrating the exponential tail.

For clarity, on a finite interval of length at least one the solution space is $X=C_z L_t^2\cap L_z^2 H_t^1$ (Dirichlet trace where appropriate). The linear semigroup maps initial $L^2$ to $X$ by the mass identity, and $L_z^1 L_t^2$ forcing to $X$ by integration. The stochastic convolution belongs to $X$ almost surely. Indeed truncate in the Laplace eigenbasis, apply the unweighted energy identity to differences and the $L^2$ martingale maximal inequality, and use the trace tail tending to zero. The bound on the expected squared supremum follows by absorbing the square root of that supremum times the noise trace by Young's inequality. On a distance interval of length $l\le1$,
$$
 \int\|u\|_\infty^2 dz\le (l+2\sqrt l)\|u\|_X^2,
$$
using the one-dimensional bound $\|u\|_\infty^2\le\|u\|_2^2+2\|u\|_2\|u_t\|_2$ (take the sum norm in $X$). The cubic is thus locally Lipschitz from $X$ to $L_z^1 L_t^2$ with constant at most $6(l+2\sqrt l)$ times the squared ball radius. The contraction construction after subtracting the stochastic convolution gives a local solution and convergence of Laplace projections on every bounded portion of its existence interval. For (6) one may first project this solution, test with $w$ and pass to the limit after stopping on bounded $X$ balls. The projected cubic converges in $L^1L^2$, gradients converge in $L^2$, and the noise converges in Hilbert–Schmidt norm. The unweighted bound (7) excludes explosion, since a bounded $X$ norm gives an integrable forcing and a terminal $L^2$ trace for restarting. These arguments also justify using periodically restricted noise or a different coupling of its drivers.

### 2.2. A window estimate

Fix a unit interval $I$ and $R\ge2$. Let $J$ be its enlargement by $R+1$ at each end, contained in a common coordinate patch of two solutions $U,V$. They may have different initial data, complex diffusion constants $d,d'$ and additive noises, with the same $\gamma$. Couple the noises jointly by deterministic linear maps of white noise. Let $q$ bound the pointwise variance rate of their **difference** on $J$, including $v$. Write
$$
 H=\sum_{u=U,V}\left(\sup_z\int_J |u|^2+a_*\int_0^1\!\int_J|u_t|^2\right),
 \qquad m=\int_J|U(0)-V(0)|^2.
$$
Control each term of $H$ by (7) with weight $\exp(-\mathrm{dist}(t,J))$, using circle distance on a circle. In particular $W_w\le |J|+2$. The integrated squared suprema on $J$ sum to at most $B H$ with $B=1+2/\sqrt{a_*}$.

Let $l(t)=\mathrm{dist}(t,I)$, $\chi=(1-(l-R)_+)_+$, $w=\chi^2 e^{-\lambda\min(l,R)}$, $\lambda>0$, and $Z=\int w|U-V|^2$. Now $|w'|^2/w\le\lambda^2 w+4e^{-\lambda R}{\bf1}_{J}$ on its support. With $G=\|U\|_{\infty,J}^2+\|V\|_{\infty,J}^2$ we have
$$
\begin{split}
 dZ+\tfrac12 a_*\int w|(U-V)_t|^2dz
 &\le [C_0(1+\lambda^2)+6|\gamma| G]Z\,dz+dN\\
 &\quad+\big[C_0 e^{-\lambda R}\int_J|U-V|^2
  + C_0(1+\lambda^2)|d-d'|^2\int_J|V_t|^2+q|J|\big]dz,\\
 d[N]&\le 2q|J| Z\,dz .                                      \tag{8}
\end{split}
$$
For example $C_0=100(1+A^2)(1+1/a_*)$ suffices. For the mismatch integrate $(d-d')V_{tt}$ by parts. The gradient product costs $a_*/2$ of the dissipation coefficient and $2|d-d'|^2/a_*$ on $|V_t|^2$. For the weight derivative product use $2xy\le x^2+y^2$ with $x=|w'||U-V|/\sqrt w$. Treat the diffusion cross term with $a_*/2$ also. The noise covariance on $J$ has norm bounded by its trace.

Stop when the cumulative version of $H$ reaches $2M$, $M\ge1$ (stop immediately if already above). The stopped martingale has expected absolute maximum at most $2\sqrt{8q|J|M}$ by the bracket bound. On $H\le M$, Gronwall up to distance one therefore gives
$$
 \mathbb E[{\bf1}_{H\le M} H_I(U-V)]\le
 4 e^{C_0(1+\lambda^2)+6|\gamma|B M}
 \left[m+2C_0 M e^{-\lambda R}
  +C_0(1+\lambda^2)|d-d'|^2 M/a_*+q|J|+2\sqrt{8q|J|M}\right],       \tag{9}
$$
where $H_I$ uses the norm in the definition of $H$ for a single field on $I$. Indeed bound $Z$ plus the accumulated dissipation together by Gronwall, then take the two suprema. In a random input coupling use the expectation of $m$. In particular
$\lambda=R/(2C_0)$ makes the boundary exponent $-R^2/(4C_0)$ apart from the constant and the term linear in $M$.

For the line, fix $I$ and compare Dirichlet solutions on increasing intervals using common launch and noise on the overlap. Here $m=q=|d-d'|=0$. For $M=R^{3/2}$ the exceptional probability tends to zero by (7), and (9) tends to zero. This proves Cauchy convergence in probability locally in $X$, by taking any common interior $J$. The limit is measurable (or take an almost surely converging subsequence on the countable unit cells). The weak equation passes to the limit by the local cubic estimate. The weighted bounds pass by lower semicontinuity on increasing bounded windows, and the same interior test proves uniqueness among solutions obeying these bounds. This construction is independent of the exhaustion. At zero launch the field is stationary in retarded time. For random launches independent of noise these estimates apply by conditioning.

### 2.3. The two scales

Here is the uniform form used later. Average over a list of unit cells in which the mean of $\mathbb E H$ is at most $C_P(R+1)$ and the mean of the corresponding single-cell energies is at most $C_P$. On $H>M=R^{3/2}$ the average first moment of the $L^2(I)$ distance at the output is bounded by
$$
 (2 C_P)^{1/2}\big(C_P(R+1)/M\big)^{1/2}                       \tag{10}
$$
by Cauchy–Schwarz. On the complement use the square root of the averaged (9). First increase $R$ to kill (10) and the boundary term, then at this **fixed** $R$ make the mean $m$, $q$ and $|d-d'|$ small. One may also average the $q$ bounds by concavity. This order avoids any demand for exponentially localized band-limited pulses. In particular an energy spike is charged in first moment, without an assumption of uniform integrability of input powers.

## 3. A sharp band receiver under a mean-only constraint

The line noise has infinite total energy. A record must be defined before using it in a mutual information. Couple $U^f$ and $U^0$ synchronously and write $V=U^f(1)-U^0(1)$, $N=U^0(1)$. On $I_i=[i,i+1]$, set
$$
 M_i=\int e^{-\mathrm{dist}(t,I_i)}|f(t)|^2dt,\qquad \sum_i M_i\le 6\|f\|^2 .
$$

**Small-input estimate.** For some effective $\theta\in(0,1)$,
$$
 \mathbb E\|V\|_{L^2(I_i)}^2 \le C(M_i+M_i^\theta).             \tag{11}
$$
For $M_i\ge1$ this follows from (7). For $0<M_i<1$ put $l=\log(1/M_i)$ and $R=\sqrt{C_0 l}$ when $l$ is large. With $\lambda=R/(2C_0)$ this gives $C_0\lambda^2=l/4$ and $\lambda R=l/2$. Both the local squared discrepancy and the weighted initial energy for $J$ are at most $e^{R+1-l}$. Put $M=\eta l$ where $0<\eta\le1$ and $6|\gamma|B\eta\le1/8$. Then (9) at the indicated $\lambda$ bounds the good contribution by a constant times
$$
 e^{l/4+l/8}\big[e^{R+1-l}+2 C_0\eta l e^{-l/2}\big].
$$
Once $R+1\le l/4$ this is at most $e^{-3l/8}+2C_0\eta l e^{-l/8}=O(e^{-l/16})$. By (7) the exceptional probability is at most $2e^{-\eta l/(8e^{c_*+1}(1+2v))}$ once $4e^{c_*+1}(1+v(2R+5))\le\eta l/2$. The single-cell fourth moment is bounded independently of $l$ by (7). Cauchy–Schwarz proves (11) with $\theta$ the smaller of $1/16$ and $\eta/(16e^{c_*+1}(1+2v))$, extending over the bounded gap by (7). All large-$l$ cutoffs here can be obtained by solving quadratic inequalities in $\sqrt l$ or bounding $l e^{-l/16}\le16$. Zero is exact.

In sums of deterministic tests against $V$, a row bounded on $I_i$ by $C/(1+|i-j|)$ has a tail **outside** $[-Kn,(K+1)n]$ of root mean square at most
$$
 E_K=C'\big[(P/K)^{1/2}+(P/K)^{\theta/2}\big]                 \tag{12}
$$
for $0\le j<n$ and arbitrary random launches with the budget. Indeed use Minkowski, Jensen on $M_i^\theta$ and Hölder with exponents $1/s,1/(1-s)$ for $s=1/2,\theta/2$. The sum of $(1+|i-j|)^{-1/(1-s)}$ in the tail is bounded by $2(1-s)(Kn)^{-s/(1-s)}/s$. Take integer $K$. The sinc rows, and the rows for $c$ and $1_{[-\pi,\pi]}-c$, have such a common envelope by bounded variation. This also proves convergence of the corresponding integrals in mean square. In the near interval the expected squared norm of $V$ is at most $C(1+K+P)n$ by (7) and summation.

For $N$, stationarity and (7) give finite variance $V_0=\mathbb E\int_0^1|N|^2$. There is a mean-square continuous stationary version in the mean-square sense used for integration. Indeed averages over translated short intervals converge in local mean square by continuity of translations in $L^2$ and stationarity makes the mean squared difference of two such averages constant in time. Apply the spectral representation of the stationary covariance (Bochner's theorem) with a finite measure of mass $V_0$. A sinc row truncated symmetrically about its center has a uniformly bounded Fourier transform by the bounded sine integral. It converges pointwise to the rectangular multiplier with half values at the two endpoints, times the translation phase. Dominated convergence in the spectral measure defines (2) even with a spectral atom. Smooth rows give their usual multipliers. This also fixes the meaning of infinite digital filtering below.

Let $S$ be the $n$ observations before detector noise and $S_c$ their smoothly tapered counterparts (same detector variance after tapering). We have
$$
 \mathbb E\|S\|^2\le n B_P,\qquad
 \limsup_{n\to\infty}n^{-1/2}(\mathbb E\|\Pi(S-S_c)\|^2)^{1/2}
 \le e_0=C\tau\sqrt{1+K+P}+E_K,                              \tag{13}
$$
for an orthogonal projection $\Pi$ of codimension at most $rn+O(1)$. Constants may be enlarged to cover the three row envelopes. The first estimate follows from Bessel on the near part with $K=4$, (12) and the stationary variance. For the second, the difference operator restricted to near times has squared Hilbert–Schmidt norm at most $n\delta$ by Parseval. Drop its left singular vectors for singular values above $\tau$. Also drop discrete Fourier frequencies within $2\pi\delta$ of the band endpoints modulo $2\pi$, at most $2\delta n+2$ dimensions. Project onto the common remaining space. For a stationary spectral wave in the transition bands, each remaining coefficient of its length-$n$ exponential is bounded by $1/(\sqrt n\sin(\pi\delta/2))$ by the geometric sum. Thus the remaining stationary error energy is $O_\delta(V_0)$, uniform in $n$. This proves (13). The effective constants can for example be taken by adding the three root mean squares from the near, tail and stationary estimates above, using the absolute inverse-transform row bounded by $4/(1+|i-j|)$ on $I_i$ for each multiplier.

Deleting the discarded coordinates from $S+\sigma Z$ costs at most $n\beta+o(n)$ in information. Use the chain rule, the Gaussian bound with total energy $n B_P$, and condition additionally on the whole optical field in the negative entropy. The retained and discarded detector noises are independent. Restoring the discarded coordinates of the *tapered* channel for the converse can only increase information.

## 4. Smooth observations, dilation and independent circles

Write $\ell_g$ for the inverse Fourier transform of a smooth real even taper $g$. These functions are rapidly decreasing, with effective bounds by integrating by parts. Bounds through four derivatives suffice. For the numerical prescriptions below one can also use a piecewise polynomial cutoff on a transition interval, obtained by integrating $x^6(1-x)^6$ on $[0,1]$, normalized to unit integral and reversed, with the transition ending halfway to the band edge. Only the stated finite derivative bounds are needed.

### 4.1. Uniform comparison for a smooth channel

Call the real-line experiment with raw sequence $x\in\ell^2(\mathbb Z)$, synthesis $\sum x_l\ell_h(t-l)$ and analysis by translates of $\ell_h$ the smooth channel. Include arbitrary out-of-record coefficients in the raw energy. For a record of $m$ slots, full blocks of length $b$ and a remainder, replace each full block by $Q_b$ on just its own raw symbols. Replace the final incomplete block by zero optical output. The conditional joint law of the replacements is a product. There is a coupling of the two optical records, say $A,\widetilde A$, satisfying, for fixed $h$,
$$
 \lim_{b\to\infty,\ b\ {\rm odd}}\limsup_{m\to\infty}
 \sup_{\mathbb E\|x\|^2\le mP}\ \frac1m\sum_{j<m}\mathbb E|A_j-\widetilde A_j|=0.       \tag{14}
$$
Here and below record sums start at zero.

Use the restrictions of the same white driver to each disjoint block as the circle drivers. Its circle kernel is
$$
 k_b(s)=\frac{\sin(\pi s)}{b\sin(\pi s/b)} .
$$
At any point at distance at least $g$ from a seam, $1\le g<b/2$, the difference variance rate is at most $C v/g$. Outside the block integrate $|k|^2$. Inside, for $|s|\le b/2$ use $|k_b-k|\le C|s|/b^2$ by the sine remainder. For $b/2<|s|\le b-g$ use $|k_b|\le1/(2(b-|s|))$. The squared integrals give the claim (for instance $100v/g$ suffices). The periodization of $\ell_h$ gives the exact circle synthesis and analysis by Fourier series.

Here are details of the uniform error choices.

* In a mean over the $m$ sites, the expected local mass plus integrated gradient cost on $J$ is bounded by $C(1+P)(R+1)$ for full interior sites, by summing (7). For the initial energies use $\sum_j e^{-\mathrm{dist}(t,J_j)}\le 2R+10$ on the line or the circle and the norm-one synthesis bound. On single cells the analogous bound is $C(1+P)$. The bounds also hold with any common integer shift of the line cells or a cyclic shift of the circle cells. A fixed numerical factor covers the sum of the two solutions.
* Trim a smooth analysis row to cells within $s$ of its center. The average first-moment loss on either side is bounded by the single-cell root mean square bound times the sum of the omitted cell suprema of $|\ell_h|$, using the periodic extension on circles. This tends to zero. Discard sites within $s+R+g+4$ of a seam and the remainder. Their first moments divided by $m$ cost at most the full sum of row suprema times a single-cell root mean square bound times $\sqrt{2(s+R+g+5)/b+b/m}$ on each side, by Cauchy–Schwarz.
* For each retained cell in the trimmed rows apply (9)–(10). The local initial discrepancy averaged over the record is bounded by $4(2R+6)P L_g^2$ where $L_g$ is the sum of the cell suprema of $|\ell_h|$ at index distances at least $g-2$. Indeed the line and periodic synthesis agree on the near symbols. Each remaining convolution tail has $\ell^2$-to-cell-$L^2$ norm at most $L_g$ by the triangle inequality on shifted sequences, also on each period. Sum over cells of $J$ and both tails. Take $g$ integral and at least four.

Thus choose $s$, then the local $R$, then $g$, then $b$, in that order, for any prescribed positive error. There is no per-block power limit in (14).

### 4.2. Both transfers to the actual link

For coding take the raw input supported on full blocks of the physical record. Smooth synthesis is an admissible launch of no greater cost. A contraction on the observed samples with entries $\ell_h(j-l)$ followed by independent Gaussian completion restores the correct detector variance and gives the smooth experiment up to a mean absolute error per site tending to zero. Indeed on a two-sided sequence this is exact by Fourier series, including zeroing any endpoint atom. For a finite record the omitted absolute matrix sum is bounded by $2\sum_{l\ge1}l|\ell_h(l)|$. Every missing sample has first moment bounded by $C(1+\sqrt{mP})$, by (13) for one sample at an arbitrary location with energy budget $mP$. The same bound for a smooth row follows directly from (7).

For the converse start with a physical $f$ and its $n$ slots. Take $m=\lceil n/\rho\rceil$, $x_j=f(\rho j)$ on the whole integer line. Fourier series gives $\|x\|^2=\|f\|^2/\rho$ and exact smooth synthesis of $f(\rho t)$, since $h=1$ on its support. The rescaled field $U(z,\rho t)$ has diffusion $d/\rho^2$ and kernel $\sqrt\rho\, k(\rho\cdot)$ driven by a unit white driver. Couple it to the field for the original coefficients with the same launch $f(\rho t)$ by using this same driver. The pointwise difference variance rate is $2v(1-\sqrt\rho)$ by Parseval. The two kernels have the same point variance and uniformly bounded operator norms (at most $1/\sqrt\rho$ for the dilate). In (6)–(7) use $2v$ in place of $v$ for both as a safe common bound.

From $m$ smooth observations simulate $n$ tapered observations with
$$
 A_{jl}=\rho\,\ell_c(j-\rho l)
$$
and Gaussian completion. This is a contraction since the squared norm of the infinite adjoint on a finite vector $z$ equals $\rho\int_{-\pi}^{\pi}|c(\omega)\sum z_j e^{-ij\omega}|^2d\omega/(2\pi)$. The effective row on the rescaled field has Fourier transform
$c(\omega/\rho)h(\omega)e^{-ij\omega/\rho}=c(\omega/\rho)e^{-ij\omega/\rho}$
on $[-\pi,\pi]$, zero outside. This follows by summing the Fourier series, with no alias as $\rho<1$. Consequently on the exact rescaled field the output is $S_c$. The identities hold in mean absolute value by rapid decay of the rows and (7), or first on finite cutoffs and then by the summable envelopes. The sum of omitted absolute matrix entries is $O_c(1)$ uniformly for $\rho\ge3/4$ by the same tail estimate as above.

Replacing the rescaled coefficients by the original ones **after** this composition costs arbitrarily little in mean absolute error per physical site for $\rho$ near one. Indeed the composite rows are $\rho\ell_c(\rho t-j)$ with uniform summable cell envelopes independent of $h$. Trim the rows, then apply Section 2.3 with identical initial data. The estimates hold after replacing the Lipschitz row envelope by the cell maxima at each offset from the rounded center. The centers $j/\rho$ have bounded cell multiplicity and $m/n$ stays bounded. Choose $R$ first, then $\rho$, with $c$ fixed. In particular no uniform derivative bound on $h$ as $\rho\uparrow1$ is needed. The tapered physical record is thus simulated from the smooth channel to error at most $e$ in limit superior. Apply (14) separately to the smooth channel itself, also to error $e$.

## 5. Why the bounds are operational

### 5.1. Detector estimate

Here is the clipped Gaussian comparison used in [Chen's argument](https://github.com/bochencs/pc7427-dispersive-nonlinear-fiber-shannon-limits/blob/6bf08616b0e7dabf2434288be9e452b1b5125bea/LORENTZIAN.md), with the coding limit spelled out. In units of $\sigma$, replace the radial penalty $u^2$ by $2Tu-T^2$ for $u>T$ and normalize. The normalization relative to the standard complex Gaussian is $1+d_T$ by radial integration. The divergence from Gaussian to trial noise is at most $d_T$, and every mixture of translated trial product densities has log Lipschitz constant $2T/\sigma$ for the sum of complex absolute values. The latter follows by comparing the density ratio before mixing.

For an optical record $S$ of length $n$ the trial output density $q_S$ is obtained by this replacement only at detection. The excess of cross entropy with $q_S$ over true entropy is between zero and $nd_T$ by data processing. Compare the entropies of two noisy records using the trial density of the second as common test, then reverse the roles. Under a coupling of the optical records with average expected absolute error at most $u$, using identical Gaussian noises,
$$
 |h(Y)-h(Y')|\le n(d_T+2Tu/\sigma).
$$
The same holds conditionally on a common input, averaging the conditional couplings. The information cost per slot is at most $2d_T+Ju$. All entropies here are finite by Gaussian smoothing and second moments. For projections in (13) take orthonormal coordinates on the retained space, using Cauchy–Schwarz to pass from the root mean square bound to the absolute sum divided by $n$.

### 5.2. Converse

Write $G_n$ for the normalized physical information supremum in (3). From (13) and the detector estimate it suffices to bound the tapered observation information up to $\beta+2d_T+Je_0$ in limit superior.

Restore all tapered coordinates first. The simulation in Section 4.2 and data processing cost a further $2d_T+Je$ per physical slot. This order is important since an orthogonal projection can increase the sum of absolute errors. The change from smooth to independent circles costs at most $2d_T+Je$ per smooth slot by (14). Given the raw sequence the circle outputs are independent with laws determined by the separate block inputs. Subadditivity of entropy, conditional additivity and concavity in power give a normalized upper bound $F_b+o(1)$ on their information. Indeed with $m'=b\lfloor m/b\rfloor$ the bound at finite length is $(m'/m)F_b(mP/m')$ where the argument indicates power. Concavity, monotonicity and $F_b(0)=0$ suffice. Thus $\limsup G_n$ is bounded by the right side of (5).

### 5.3. Coding without a memoryless assumption on the line

Fix a finite input law at strict power slack on $Q_b$, with information $I_b$. Use independent such letters (each is a vector of length $b$) for the full blocks of each raw codeword and zero elsewhere. For an output block $y$ use metric
$$
 s(x,y)=\log q(y\mid x)-\log q(y),
$$
both trial densities for this law. For every $y$, $\mathbb E_X e^{s(X,y)}=1$. The expected score under the actual circle law is at least $I_b-bd_T$ by the two divergence identities, and the score is $J$-Lipschitz. For fixed $b,T$ it is integrable by the Lipschitz bound and the finite input alphabet.

On independent circles the normalized score of the transmitted word concentrates about its expectation by the law of large numbers. On the physical record processed as in Section 4.2 its normalized expected absolute change is at most $Je+o(1)$ in the limit-superior sense. Choose a fixed positive threshold margin $\epsilon$ below the mean, in rate per physical slot. The probability cost of changing records at this margin has limit superior at most $2Je/\epsilon$ by Markov and the law of large numbers. Every competing codeword is independent of the processed output. Its probability of exceeding a total score threshold $nR'$ is at most $e^{-nR'}$, even if the observed blocks are dependent. A union bound works at every rate strictly below $R'$. Codewords exceeding the budget have vanishing fraction in expectation by strict slack, raw independence and the norm-one synthesis map. Remove them and expurgate to maximal error with arbitrarily small rate loss. The auxiliary independent completion noise at the decoder can be fixed for average error before expurgation.

To be precise about (5), the fixed-$b$ lower expression is an **asymptotic bracket**, not a reliability conclusion from a fixed nonzero Markov error. The following argument gives its stated bound with no ergodicity assumption. For fixed $h,b$ the comparison in (14) used for this coding experiment has an ergodic realization:

* Extend the iid block inputs to both ends of the line with the same finite alphabet. The launch is bounded because the row envelope is summable. Section 2 constructs the solution also for this bounded launch on the whole line, since $Y(0)=O(R+1)$ locally, with the implied constant allowed to depend on $b$ and the alphabet. The construction is translation equivariant by uniqueness. The smooth observed field, circle outputs and their coordinate absolute differences form a stationary ergodic block process, being functions of the two-sided iid input blocks and independent white-noise restrictions to the same blocks. Each statistic is integrable.
* Couple the finite experiment to it by using the same input blocks in the record and the same full driver. For fixed $R$ the initial squared mismatch on $J$ tends uniformly to zero as the distance to the record ends increases, by summability and bounded symbols. The single-cell moments are uniformly bounded. Apply (9)–(10), first taking $R$ large then the distance large, and truncate smooth rows as in (14). The mean absolute difference per slot tends to zero. The decoder filtering omission also tends to zero in this mean.
* By the ergodic theorem the normalized optical discrepancy for the extended experiment tends to its constant mean, which is at most $e$ by the previous comparison back to (14). Hence the finite-experiment discrepancy is at most $e+o_{\mathbb P}(1)$ in the one-sided sense. Use identical detector noise for this coupling, adding the same Gaussian to both optical records after completion on the physical side. Thus every rate strictly below $I_b/b-d_T-Je$ has error tending to zero. This argument uses only smooth observations on the extended process.

Finite laws with strict slack approach $F_b$ by Section 6. This proves the left side of (5). Fano gives $C(P)\le\liminf G_n$ for codes at all large durations (the converse also bounds any subsequential rates). Squeezing with (5) gives the limit in (3). The upper bound $L$ follows by making all errors and $1-\rho$ vanish. Thus a guard construction has not imposed guard intervals on the physical channel or on the converse input.

## 6. Effectivity of the brackets

This section gives a terminating prescription. Complexity can be very high. Computable real and complex inputs here mean access to enclosures to arbitrary precision, with the strict positivity assumptions of Section 1. Take a positive target accuracy. The zero-power endpoint can also be handled by concavity bounds or the small-power estimate at the end of this section.

1. **Outer parameters.** All constants preceding (14) can be formed by the indicated inequalities. For example an upper bound for the $j$-th moment of $H_w$ is the integral of $[2e^{c_*+1}(Y(0)+vW_w+(1+2v)s)]^j e^{-s}$ on $[0,\infty)$. For a shifted unit cell the sum over centers of the exponential weights is at most six, with an extra factor two sufficient for rounded noninteger centers. In (11) one can use the bound $2(H_{I_i}(U^f)+H_{I_i}(U^0))$ on the cell discrepancy and the displayed second moments on the exceptional event. For (12) one may sum the resulting bounds for each of the two exponents after multiplying by the row envelope. For (13) add the near, tail and stationary root bounds, then square for $B_P$ at $K=4$. For smooth rows use the integral norms of the multiplier and its first four derivatives, divided by $2\pi$, with the inverse-power envelopes from integration by parts. In (10) one may use the sum of the two expected single-cell bounds for $C_P$, enlarged for the $J$ estimates using $2R+10$ and $|J|+2$. These recipes only require upper bounds. Take integer $T,K$, rational $\tau,\delta$, then rational tolerances for truncations and first-moment errors. In (14) and the dilation step sum the row suprema times the square root of (9) plus (10). Choose the radii in the order given there, with strict margins. All tests of smallness can use strict upper enclosures. The finite-record omissions vanish with $n$ and do not enter the gap in (5).

2. **Input truncation.** At fixed $b$, replace $\|X\|>M$ by zero. The probability $p$ is at most $bP/M^2$. The lost information per block is at most
$$
 H_2(p)+p b\log(1+(P/p+v)/\sigma^2)
$$
by adjoining the event indicator, conditioning and using concavity for the output mixture after replacement. Here $H_2$ is binary entropy in nats. The bound follows because information after replacement is at least the conditional contribution of the event of no replacement, weighted by its probability. The expression tends effectively to zero. Use $bP/M^2<1/2$ for monotonicity. On the bounded ball, the same-noise energy comparison on the circle (no boundary term) gives uniform continuity of the output in expected norm. Explicitly cut the sum of the two unweighted energies at $H_*$ using (7), bound the squared difference on the good event by $\exp(6|\gamma|B H_*)$ times its initial value, and the complementary first moment by Cauchy–Schwarz. Round each Cartesian component toward zero on a grid. This cannot increase power and costs arbitrarily little information by Section 5.1. Conditional on the original letter the rounded channel depends only on the rounded letter, so this gives the information of the rounded law itself.

3. **Computing a circle law.** Use Laplace projections $P_N$ to frequencies $|l|\le N$, $N>b$, for numerical integration only. Here are uniform error controls on the bounded input ball. Stop on the complement of the event where both unweighted energies in (7) are bounded by $H_*$ and all $b$ complex Brownian suprema are bounded by $M_*$. Failure probability has an explicit bound from (7) and the real Brownian reflection bound on the two components. On this event
$$
 \int_0^1\||u|^2u\|_2^2 dz\le H_*^3(2+8/a_*),
$$
by squaring the one-dimensional supremum inequality. The high part of the true field has zero initial data and no direct noise. Testing its equation with the negative second derivative gives
$$
 \sup_z\|\partial_t(1-P_N)U\|_2^2
 \le |\gamma|^2 H_*^3(2+8/a_*)/a_* .
$$
The test follows also by finite spectral truncation of the linear equation with its given forcing. Its $L^2$ tail is bounded by the square root times $b/(2\pi N)$. The low-mode difference $P_N U-U_N$ from the Galerkin solution starts at zero and has no noise. By the contraction of the linear evolution the norm is bounded by the integral of $3|\gamma| G$ times the norm plus tail inside the integral. Use $\int G\le2BH_*$ and Gronwall. On failure, the expected output error is bounded by Cauchy–Schwarz and (7). This gives effective first-moment convergence without a uniform bound on individual codeword peaks in the original problem.

For clarity about the remaining finite stochastic integral calculation, replace the Galerkin drift outside the ball of radius $\sqrt{H_*}+1$ by composition with radial projection onto this ball. It agrees on the good event. Its global bound and Lipschitz constant follow from the maximal Laplace eigenvalue and $\|u_N\|_\infty\le\sqrt{(2N+1)/b}\|u_N\|_2$. Subtract its additive Brownian path. Polygonal interpolation on mesh $1/m$ then changes the field by at most the path sup error times the exponential of the drift Lipschitz constant by Gronwall. A union of reflection bounds on the $2b m$ real increments controls that error (use twice the maximal within-step increment). Restrict the Gaussian increments to a finite box and quantize there, assigning the discarded mass to zero, using Gaussian tails. On the box the ordinary integral equation is computable, for example by Euler with the bound on the drift and the maximum slope of the polygonal paths. Project the final approximate signal onto the radius $\sqrt{H_*}+1$ ball. This cannot increase error on the good event. On discarded or exceptional events use the true second moment and the output radius times failure probability. Choose $H_*$ first by exponential tails, then $N$ and the path errors. This yields finite Gaussian mixtures after detection with certified first-moment coupling to each desired conditional law. Section 5.1 controls the information error uniformly in the finite prior.

4. **Optimization.** For a grid of size $m_0$, round the nonzero-letter probabilities down to multiples of $1/L_0$ and move the excess to the zero letter. Two laws at total variation $\alpha$ differ in information by at most $H_2(\alpha)+\alpha\log m_0$, by decomposing into common and residual laws. Finite mixture information is computable by box quadrature. The log density lies between $-b\log(\pi\sigma^2)-(\|y\|+\sqrt{H_*}+1)^2/\sigma^2$ and $-b\log(\pi\sigma^2)$, giving Gaussian tail control. For nonrational powers use strict rational slack by mixing with the zero letter, losing at most the mixing weight times the information bound by concavity. One may bracket $P>0$ by rational powers and use $F_b(P_2)-F_b(P_1)\le (P_2/P_1-1)L(P_1)$. Thus even equality of arbitrary computable costs need not be tested. At $P=0$ the launch vanishes. For a uniform stopping rule near zero use (11)–(12) on $V$ alone with $K=4$. Jensen on the near cells gives $n^{-1}\mathbb E\|S(f)-S(0)\|^2\le C(P+P^\theta)$. Give the independent optical driver to the receiver and use the Gaussian bound. This rate tends effectively to zero.

These finite calculations and (5) require no oracle for capacity or for coding success.

## 7. Certified operating points

Here is a separate analytic lower bound to accompany the converging algorithm. It uses the entire continuous propagation equation, with no independence assumption on its output samples. Take $D=1/\pi^2$, $\gamma=1$, $\alpha=a\pi^2\in(0,1/20]$. Thus the band-edge linear phase magnitude and the nonlinear phase at intensity one over one length are both one radian. The **budget** is one. The tests below deliberately use less than the allowed power. They do not assert optimality of Gaussian inputs or a measured rate at a fixed launch intensity of one.

Fix $0<q<r<\rho$. On the auxiliary circle excite just the $m_b$ frequencies $|\omega|\le q\pi$ with independent centered circular Gaussian coefficients of variance $bp/m_b$ for $p\le1$. They lie in the plateau of $h$. Write $\langle\cdot\rangle_b$ for the spatial average over the circle. The launch and the field are translation stationary on that circle. We will use
$$
 \mathbb E\langle |U|^2\rangle_b\le p+v,\qquad
 \tfrac12\mathbb E\langle |U|^4\rangle_b
 \le H+o(1),\quad H=p^2+p q^2/3+v/3+2vp+v^2 .               \tag{15}
$$
The second bound follows from the defocusing Hamiltonian $\langle D|U_t|^2+|U|^4/2\rangle_b$. In a spectral Galerkin projection the imaginary drift is $-i$ times the projected complex gradient of the Hamiltonian (using the spatially averaged inner product), hence contributes zero. The real diffusion contributes a nonpositive quantity since
$\Re(\partial_t(|U|^2\bar U)U_t)=|U|^2|U_t|^2+2(\Re\bar U U_t)^2$.
The noise adds $Dv b^{-1}\sum_{|l|\le(b-1)/2}(2\pi l/b)^2\le v/3$ per unit length to the derivative energy and $2v\langle|U|^2\rangle_b$ to the quartic. Integrate the latter using $p+vz$ for the mass bound. The Gaussian initial quartic contribution is $p^2$ and the initial derivative term tends to $pq^2/3$. Stopping, the mass estimate and Fatou give (15) through the projection limit uniformly as an upper bound at each $z$. Thus $\mathbb E|U(z,t)|^3\le\sqrt{2(p+v)(H+o(1))}$ by Cauchy–Schwarz. In integrated form we may use the sharper factor $\sqrt{2(p+vz)(H(z)+o(1))}$ with $H(z)=p^2+p q^2/3+vz/3+2vpz+v^2z^2$.


Postprocess the output Fourier coefficients by the trapezoid $\psi(x)$, $x=\omega/\pi$, flat through $q$ and decreasing linearly to zero at $r$ in absolute frequency. The receive taper is also flat there. Evaluate the resulting polynomial at $m_b$ equally spaced times. Compare with the values $X'$ of the **linearly propagated noiseless** launch on the same grid. These latter samples are a nonsingular transform of the excited modes. Their covariance eigenvalues are $p e^{-2\alpha x_l^2}$ by discrete Fourier orthogonality. Thus their entropy per sample tends to $\log(\pi e p)-2\alpha q^2/3$.

The purely Gaussian part of the difference, including the linear stochastic convolution and detector noise, has variance per sample at most $(v+\sigma^2)((r+2q)/3+o(1))$ by integrating $\psi^2$. Its mean absolute value is at most $\sqrt\pi/2$ times the square root of this bound. It need not be independent of the nonlinear remainder.

For the Duhamel term put $A_1=(r+q)/2$, $A_2=(r-q)/2$, $B_0=2|\alpha+i|A_1A_2$. The convolution kernel with multiplier $\psi(x)e^{-(\alpha+i)s x^2}$ has $L^1$ norm at most
$$
 J_0(s)=\sqrt{A_1/A_2}\sum_{j\ge0}
      \frac{(s B_0)^j}{j!(2j+1)} .                        \tag{16}
$$
Indeed $\psi$ is the convolution of the two symmetric interval indicators of half-widths $A_1,A_2$ divided by $2A_2$. Write $x=y+w$ and expand the mixed exponential. The inverse kernel of each summand is the product of the two separate inverse transforms divided by $A_2$, with the factor $(-2(\alpha+i)s)^j/j!$. With measure $dx/2$, the separate $L^2$ norms are bounded by $A_i^{j+1/2}/\sqrt{2j+1}$. Cauchy–Schwarz and periodizing the line kernel prove the same bound on the circle.

Integrate (16) at $s=1-z$ against the cubic moment. The kernel bound decreases in $z$ and the upper bound from (15) increases. Their integral is at most the product of their integrals (integrate the product of oppositely signed differences over two copies of the interval). Apply Cauchy–Schwarz in $z$ to the latter moment integral. Let $r\uparrow1$ along choices $\rho>r$ as the errors in (5) vanish. The resulting limiting upper bound on the mean absolute error per sample is
$$
 \begin{split}
 d_0&=\sqrt{\frac\pi4(v+\sigma^2)\frac{1+2q}{3}}
       +\sqrt{2(p+v/2)\,\bar H\,\frac{1+q}{1-q}}
         \sum_{j\ge0}\frac{B_1^j}{j!(2j+1)(j+1)},\\
 \bar H&=p^2+p q^2/3+v/6+vp+v^2/3,\qquad
 B_1=|\alpha+i|(1-q^2)/2 .
 \end{split}                                                \tag{17}
$$
For fixed $r<1$ take the limit inferior over odd $b$ first. The lower bound (5) holds for every sufficiently large such $b$, so this use of iterated limits is legitimate.

For any complex error with first absolute moment at most $d_0$, its entropy is at most $\log(\pi e^2 d_0^2/2)$ by testing against $2e^{-2|w|/d_0}/(\pi d_0^2)$. Apply this bound conditionally via the product test density centered on the processed observation, using its mean error (with arbitrarily small slack). Since $m_b/b\to q$, data processing and the preceding entropy calculation give
$$
 C(P)/\log 2\ \ge\
 q\log_2\left(\frac{2p}{d_0^2\exp(1+2\alpha q^2/3)}\right),\qquad P\ge p .    \tag{18}
$$
For $q=11/20$, $p=27/1000$, $v=\sigma^2=1/1000$ the right side exceeds $13/10$. For $q=7/10$, $p=1/125$, $v=\sigma^2=1/10000$ it exceeds $12/5$ (upper bound $\log_2(10002)$ at $P=1$). [check.py](check.py) verifies both inequalities with rationals, bounding the series tail by the ratio from the first omitted term, using upward square roots and $\pi<22/7$, and clearing the denominator of the target exponent. This certifies explicit bounds, not the optimality of the trial distributions. The two-sided limit (5) determines the optimum.

## 8. A single full-band limit with a polynomial number of propagation modes

The bracket (5) provides error control. There is also a simpler formula for its common limit, using no launch or receiver tapers. Let $F_b^\square$ use the circle from Section 1 with $h=1$ on all $b$ communication modes. Let $F_{b,N}^\square$ use the same launch, noise and readout but evolve the Galerkin equations
$$
 dU_N=\big[d(U_N)_{tt}-i\gamma P_N(|U_N|^2U_N)\big]dz+\sqrt v\,dW^{(b)}_z ,
$$
where $P_N$ retains the $2N+1$ modes $|l|\le N$ and $W^{(b)}$ is Brownian in the original $b$ modes only. Then for **any** integer sequence with $N(b)/b^2\to\infty$,
$$
 C(P)=\lim_{b\ {\rm odd}\to\infty} F_b^\square
     =\lim_{b\ {\rm odd}\to\infty} F_{b,N(b)}^\square.           \tag{19}
$$
In particular take $N=b^3$. Polynomial size here concerns the number of field modes only. There is no polynomial complexity claim for optimizing a continuous input distribution.

### 8.1. Removing the auxiliary tapers

For every $h$, $F_b^\square\ge F_b$ by input contraction and output processing with noise completion. The right inequality in (5) and $F_b\le L$ give $\liminf F_b^\square\ge C(P)$ by sending the errors to zero.

For the reverse inequality, on a flat $b$-circle first replace the receive multiplier by $c$ from Section 1. Keep the detector noise white. The central frequencies are identical in distribution. Dropping the outer frequencies costs at most
$$
 (\delta+2/b)\log(1+(P+v)/((\delta+2/b)\sigma^2))
$$
per slot by the same entropy argument as in Section 3. This inequality uses only the total optical energy bound on the circle. The modified full record still contains the central frequencies.

Take the smallest odd $m\ge b/\rho$, and write $\nu=b/m$. Rescale the $b$-circle field to the $m$-circle by $t\mapsto\nu t$. Each initial Fourier coefficient in orthonormal coordinates is multiplied by $\nu^{-1/2}$, so the new budget is $mP$ and the multiplier $h$ passes every original mode. For this rescaled process the diffusion is $d/\nu^2$, the noise on the old indices has coefficient $\sqrt{v/\nu}$, and the new indices have zero noise. Couple by sharing the old Brownian coordinates with the usual $m$-circle. The noise difference at every point has rate
$$
 \frac vm \big[b(\nu^{-1/2}-1)^2+m-b\big]=2v(1-\sqrt\nu).
$$
Both marginal fields have point noise variance rate $v$ and noise covariance operator norms at most $v/\nu$. Use (7) with the same safe enlargement as in Section 4 for large $b$.

To observe an $m$-circle, take its $h$-tapered outputs in Fourier coordinates, retain the old indices, multiply by $\sqrt{\nu}\,c(2\pi l/b)$ and take the length-$b$ inverse transform. Complete the detector noise. On the rescaled process this produces exactly the desired $c$-tapered observation. The composite signal rows on the $m$-circle are periodizations of $\nu\ell_c(\nu t-j)$, by Fourier series. Their envelopes before periodization are summable uniformly for $\nu\ge 3/4$. By Section 2.3 and the trimming argument of Section 4.2, replacing the rescaled process by the usual one costs an arbitrarily small mean absolute discrepancy per slot for fixed $c$, then $\rho$ near one, then $b$ sufficiently large. Indeed the local initial discrepancy is zero, both energies have the required averaged bounds and the centers $j/\nu$ are separated on that circle. Thus for arbitrary $e>0$ the limit superior of $F_b^\square$ is at most
$$
 \delta\log(1+(P+v)/(\delta\sigma^2))+2d_T+Je+
   \rho^{-1}\limsup_{m\ {\rm odd}\to\infty}F_m .
$$
The last limit superior uses the chosen $h$ and is at most $C(P)+d_T+Je$ by the coding half of (5). Take the same order of small-error choices. This proves the first equality in (19). The inequality uses the direction $F_m\le C(P)+d_T+Je$ established by coding, without assuming a converse for an arbitrary periodically reset physical fiber.

### 8.2. A polynomial spectral cutoff

A direct global stability estimate could cost an exponential in the record length. Instead couple $U$ and $U_N$ on the same $b$-circle by identical inputs and noise. The Galerkin equation differs from the full drift evaluated at $U_N$ by $\partial_t G_N$, where
$$
 G_N=i\gamma\partial_t^{-1}(1-P_N)(|U_N|^2U_N).
$$
The inverse acts only on discarded modes. Denote the sum of the two full-circle energies of type $H$ in Section 2.2 by $\mathcal H$. Both satisfy the global mass bound, including the Galerkin field by orthogonality. Thus $\mathbb E\mathcal H\le C(1+P)b$ uniformly in the launch law, $b$ and $N$. On $\mathcal H\le L_0 b$, Section 6's cubic bound gives
$$
 \int_0^1\|G_N\|_2^2 dz
 \le |\gamma|^2\left(\frac{b}{2\pi(N+1)}\right)^2
       (L_0 b)^3(2+8/a_*) .                                  \tag{20}
$$

Use (8)–(9) on a fixed window with $m=q=0$ in their local error notation. There is no martingale in the difference. The term $|d-d'|^2\int_J|V_t|^2$ in (8) is replaced by $\int_J|G_N|^2$ by exactly the same integration by parts, now without any coefficient mismatch. Hence in (9) replace $|d-d'|^2 M/a_*$ by the integrated local squared primitive, averaged on the additional good event $\mathcal H\le L_0 b$. Its mean over the $b$ windows is bounded by $(2R+6)/b$ times (20), which tends to zero for fixed $R,L_0$. Only **averaged** local energy bounds are needed. They follow by counting the multiplicity of the windows for the integrated gradient and at the terminal time. For the supremum inside a local energy there is one extra point, addressed below.

For $U_N$, test the unprojected equation with this divergence forcing against the weight $w=\exp(-\mathrm{dist}(t,J))$ on the circle. The two extra products cost at most
$$
 (a_*/2)K_w + Y + (1+2/a_*)\int w|G_N|^2 .
$$
After discounting by $e^{-(c_*+2)z}$ the same martingale estimate as in (7) yields a bound on $H_w$ with the right side enlarged to
$$
 4 e^{c_*+2}\left(Y(0)+vW_w+(1+2v)s+
              (1+2/a_*)\int_0^1\!\int w|G_N|^2\right)
$$
outside a set of probability $e^{-s}$. This inequality holds simultaneously with any further event restriction in expectation by using the positive excess of the discounted martingale over its bracket charge, whose tail is exponential. Sum over centers using $\sum w\le 2R+10$ and (20). The mean of $\mathbb E[{\bf1}_{\mathcal H\le L_0 b} H]$ for the windows is therefore at most $C_P(R+1)+o(1)$ for fixed $R,L_0$. This step avoids interchanging the sum of local suprema with a supremum of the sum.

On $\mathcal H>L_0 b$ the averaged first-moment error on unit cells is bounded by $C_P/\sqrt{L_0}$ by Cauchy–Schwarz and the terminal mass. On the remaining event use (10), then the modified (9). Choose $L_0$ large, $R$ large and finally $b$ large. This proves vanishing mean absolute error for smooth receive rows by the same summable-tail truncation as before. Remove a $\delta$ fraction of edge modes on **both** sides as in Section 8.1 before this comparison. The entropy estimate of Section 5.1, first at fixed $T,\delta$ and then as $T\to\infty,\delta\downarrow0$, proves uniform convergence of the normalized information differences over every input law under the mean budget. Taking suprema proves the second equality of (19). The proof supplies a sufficient cutoff. It does not give a necessary growth rate.

## 9. A separate test with actual codeword power tending to one

The tests in Section 7 optimize under an inequality constraint. To check that the theory also supports transmission with appreciable actual intensity, keep all coefficients and noise levels from (4). This section exhibits positive rates with every retained codeword using energy between $(1-o(1))n$ and $n$. These are deliberately conservative, separate bounds.

Take $L_1>2$, $m=\lfloor b/L_1\rfloor$, $l=b/m$, and $m$ independent uniform letters $X_j$ from $\{1,i,-1,-i\}$. On the circle use
$$
 f(t)=\lambda_m\sum_{j=0}^{m-1} X_j\phi_j(t),\qquad
 \phi_j(t)=\sum_{s\in\mathbb Z}\operatorname{sinc}^2(t/l-j-sm),
 \qquad\lambda_m=(2/3+1/(3m^2))^{-1/2}.                      \tag{21}
$$
The sinc here is $k$ from Section 1. The nonnegative $\phi_j$ sum to one by the triangular Fourier transform. Their band is $2\pi/l$, strictly inside the plateau of $h$ for $\rho$ near one. Use the raw symbols $x_j=f(j)$ for integer slots of the circle (here the slot index runs to $b-1$). Thus $\|f\|_\infty\le\lambda_m$, and the expected normalized mass is exactly one by summing the squares of the Fourier coefficients $(1-|k|/m)_+/m$ of $\phi_0$.

Here are the initial energy limits:
$$
 D\,\mathbb E\langle|f_t|^2\rangle_b\to g=2/(5L_1^2),\qquad
 \mathbb E\langle |f|^4\rangle_b\to 41/35.                   \tag{22}
$$
For the derivative use the ratio $1/10$ of the second and zeroth moments of $(1-|x|)_+^2$ and bandwidth $2\pi/l$. For the fourth moment, conditioning on time gives $\lambda_m^4(2(\sum\phi_j^2)^2-\sum\phi_j^4)$ in expectation by independence and $\mathbb E X_j^2=0$. On one unit cell of $t/l$ the periodization errors in these sums vanish uniformly. Indeed retaining the nearest $m$ integer translates leaves a total discarded sinc-squared tail $O(1/m)$, even after grouping into residue classes. For the infinite lattice the sum of sinc fourth powers is $2/3+(1/3)\cos(2\pi t/l)$ by convolving the two triangles (coefficients $2/3,1/6,1/6$). Its squared average is $1/2$. The integrated eighth power is $151/315$, since at zero the eightfold convolution of $1_{[-1/2,1/2]}$ is $\sum_{j=0}^4(-1)^j\binom8j(4-j)^7/7!$ by inclusion-exclusion on the unit cube. This proves (22).

Subtract the mass and add $1/2$ to the Hamiltonian in Section 7. The resulting energy is
$$
 \mathcal E(z)=\mathbb E\left\langle D|U_t|^2+(|U|^2-1)^2/2\right\rangle_b.
$$
The extra diffusion drift is at most $2a\mathcal E/D$. The extra Itô drift is $-v$. Using $\mathbb E\langle |U|^2\rangle_b\le 1+vz$ gives, uniformly for $0\le z\le1$,
$$
 \mathcal E(z)\le H_*+o(1),\qquad
 H_*=e^{2\alpha}(g+3/35+4v/3+v^2).                         \tag{23}
$$
These inequalities can be taken first in Galerkin equations and then passed to the limit as in (15). Differentiate the expected normalized overlap of $e^{iz}U(z)$ with $f$. The martingale term has zero expectation. Integrating by parts on the diffusion and using Cauchy–Schwarz on $\bar f(|U|^2-1)U$ gives
$$
 \mathbb E\,\Re\langle \bar f\, e^{i} U(1)\rangle_b\ \ge\
 c_*+o(1),\qquad
 c_*=1-\sqrt{H_*}\big(\sqrt{(1+\alpha^2)g}+\sqrt{3(1+v)}\big).
$$
All constants in this section are local to it.

Reconstruct the output in the $b$-mode space including detector noise, and use $Z_j$ equal to its inner product against $\lambda_m\phi_j$ after rotation by $e^{i}$. Thus $\mathbb E\Re\sum\bar X_j Z_j\ge b(c_*+o(1))$. By weighted Cauchy–Schwarz, $\int\phi_j=l$ and the partition of unity,
$\sum\mathbb E|Z_j|^2\le\lambda_m^2 l b(1+v+\sigma^2)$.
Write $\mu_j=\mathbb E[X_j\mid Y]$ on this circle. The prior satisfies $\log\mathbb E e^{\Re(\bar w X_j)}\le |w|^2/4$, by factoring $(\cosh(\Re w)+\cosh(\Im w))/2$ and using $\cosh x\le e^{x^2/2}$. Testing conditional divergence against the exponential tilt $w=2\mu_j$ gives $I(X_j;Y)\ge\mathbb E|\mu_j|^2$. Independence and Cauchy–Schwarz give a per-slot lower bound in bits of
$$
 \frac{(c_*)_+^2}{(3/2)L_1(1+v+\sigma^2)\log 2}.             \tag{24}
$$
Here the limit is a lower limit as $b$ grows. Replacing the letters by the synthesized field does not change their joint information with the observation, by the deterministic encoding and channel law.

To impose the codeword constraint, for fixed $b$ scale all letters by $1-\xi$ for arbitrarily small $\xi>0$. Information tends to the unscaled value by Section 6. Section 5.3 works directly with this finite alphabet. The raw energy per slot concentrates at $(1-\xi)^2$. For the physical launch, the loss of energy per slot relative to raw is at most
$$
 (2\lambda_m^2/b)\sum_{k\in\mathbb Z}|k|\,|\ell_{h^2}(k)|
$$
up to the incomplete block. Indeed the Gram matrix of line synthesis is convolution by $\ell_{h^2}(k)$. In the direct sum of circular convolutions it acts as the identity on these block vectors. In a shift by $k$, at most $\min(b,|k|)$ terms per block differ, each product difference bounded by $2\lambda_m^2$. Thus one may discard the vanishing fraction outside a small neighborhood of the raw mean, then let $b$ grow at fixed $h$ and send the slack and errors to zero by a diagonal choice of codes. This proves the asserted two-sided power property for any strict rate below (24).

The rational check gives more than $0.013$ bits per slot for $L_1=5/2$ and more than $0.026$ for $L_1=4$. The two pulse trains reach $80\%$ and $50\%$ of the allowed band edge in the limit. They certify operation near the power ceiling. They do not replace the larger lower bounds under the mean constraint in Section 7.

