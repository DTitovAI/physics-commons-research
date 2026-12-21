# A programmable coherent-state source using every label outcome

Denis Titov · Independent researcher · [PC-1557](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1557)

## 1. What is generated

Use $d$ optical modes, an $m$-level label, conditional linear forces, a programmable label measurement and an outcome-dependent displacement. Release the oscillators into specified normalized pulses by a passive swap with net intensity transmission $\eta\in(0,1]$. All other inputs are vacuum. We analyze an ideal transducer with stated noise and clock costs. The output is averaged over **all** label outcomes. No measurement on the emitted light selects successes.

Program distinct vectors $b_j\in\mathbb C^d$, $\alpha_j=\sqrt\eta\, b_j$, and complex coefficients with $\sum_j|c_j|^2=1$ and at least two nonzero. For $G(x)_{ij}=\exp[-(\|x_i\|^2+\|x_j\|^2)/2+x_i^\dagger x_j]$ set

$$
 Z=c^\dagger G(\alpha)c,\quad |\psi\rangle=Z^{-1/2}\sum_j c_j|\alpha_j\rangle,\quad
 \rho_{\rm tar}=|\psi\rangle\langle\psi|,\qquad
 \bar n=Z^{-1}\sum_{ij}\bar c_i c_j\,\alpha_i^\dagger\alpha_j G(\alpha)_{ij}.
$$

These pure states are non-Gaussian. On a generic complex line their Bargmann functions are sums of distinct exponentials with nonzero prefactors on the active terms. A nonzero quadratic part of a pure Gaussian exponent would have quadratic growth in the log modulus on some ray of a generic line. Without that part linear independence of the exponentials excludes equality to a single exponential. This also proves $Z>0$.

Write $\Delta=\min_{i\ne j}\|b_i-b_j\|$, $R=\max_j\|b_j\|$, $C_d=2d(d+2)$ and $\delta=\max_i\sum_{j\ne i}|G(\alpha)_{ij}|$. When $\delta<1$ the ratio $\bar n/\sum_j|c_j|^2\|\alpha_j\|^2$ lies between $(1-\delta)/(1+\delta)$ and its reciprocal (apply the Gram bound separately to each coordinate). We allow growing $m$ in fixed $d$. Either use $(m-1)e^{-\eta\Delta^2/2}$ for $\delta$ as an upper bound or use

$$
 \delta\le\sum_{k\ge1}(2k+3)^{2d}\exp(-\eta k^2\Delta^2/2).
$$

Indeed balls of radius $\Delta/2$ around points in shell $[k\Delta,(k+1)\Delta)$ fit inside the ball of radius $(k+3/2)\Delta$.

**Result.** With a linear ramp of duration $T$, holding time $\tau$, Markov energy leakage $\kappa$ during these two stages, and label coherence survival $z$, put $K=\kappa(T/3+\tau)+1-\eta$. The squared fidelity of the unconditional source can be made at least

$$
 F\ \ge\ z\exp(-C_d/\Delta^2)\,
 \frac{[e^{-KR^2/2}-\delta]_+^2}{1+\delta}.                                      \tag{1}
$$

The controlled endpoints and readout can be changed between shots. There is no $1/m$ heralding factor. Below we give a sharper matrix version, finite readouts, a clock and a matching leakage scale for balanced two-branch cats.

## 2. Erasing the label by a measurement and a displacement

Start with $\sum_j v_j|j\rangle |b_j\rangle |E_j\rangle$ with $\sum|v_j|^2=1$ and arbitrary unit vectors $E_j$ for inaccessible preparation records. We first describe an exact continuous readout. Identify $\mathbb C^d$ with $\mathbb R^n$, $n=2d$. Use the unitary Fourier transform with phase $-i\xi\cdot w$ and the probability density $p=|\widehat h|^2$, where $h$ is the $L^2$ normalization of $(1-\|\xi\|^2/\Delta^2)_+$. Its characteristic function is an autocorrelation, zero for arguments of norm at least $2\Delta$. Moreover

$$
 \int\|w\|^2 p(w)\,dw=\|\nabla h\|_2^2=
 \frac{4\int_0^1 t^{n+1}dt}{\Delta^2\int_0^1 (1-t^2)^2 t^{n-1}dt}
 = C_d/\Delta^2 .
$$

Thus the characteristic function is twice continuously differentiable and its first two derivatives vanish there too, including the boundary.

Use the measurement bras $L_w=\sum_j e^{-2i\,{\rm Im}(b_j^\dagger w)}\langle j|$ with base measure $p(w)dw$. Each off-diagonal of $\int L_w^\dagger L_w\,p(w)dw$ vanishes by the frequency norm $2\|b_i-b_j\|$, and each diagonal is one. Apply $D(w)$ to the signal for result $w$. By the Weyl relation the resulting vector relative to that base measure is

$$
 \Phi(w)=\sum_j v_j D(b_j)|w\rangle |E_j\rangle.
$$

The observed density is $p(w)\|\Phi(w)\|^2$. Confusing the two measures or using only half the Weyl phase would invalidate this argument. Radial symmetry gives $\int |w\rangle p(w)dw=a|0\rangle$ by common phase rotation, with $a=\int e^{-\|w\|^2/2}p(w)dw$. The covariance of $\Phi$ is positive, so

$$
 \rho_{\rm joint}=\int |\Phi(w)\rangle\langle\Phi(w)| p(w)dw
 \succeq a^2|\Phi(0)\rangle\langle\Phi(0)|,\qquad
 a^2\ge e^{-C_d/\Delta^2}.                                                          \tag{2}
$$

This bound has no factor growing with the number of labels. $\Phi(0)$ need not have unit norm. Apply any subsequent channel to both sides. The mean squared feedback displacement under the **observed** law is $C_d/\Delta^2$. The mean output photon count is exactly $\eta(\sum |v_j|^2\|b_j\|^2+C_d/\Delta^2)$. To see both identities, evaluate before the correcting displacement, where off-diagonal label terms carry the full oscillating phase. Multiplication by $\|w\|^2$ or the displaced number operator gives polynomials of degree at most two times those phases. Their off-diagonal integrals vanish by the derivatives above.

### Finite readouts

For each program there is a discrete rank-one POVM with at most $m(m-1)+4$ outcomes preserving completeness, the final scalar fidelity and both means just computed. Take the $m(m-1)$ real off-diagonal coordinates of $L_w^\dagger L_w$ and the three unnormalized scalar integrands. The diagonal is fixed. The barycenter of these integrable coordinates is in their convex hull. Indeed it lies in the closed hull by separation. On a relative boundary a supporting inequality must be saturated almost surely, reducing dimension. Otherwise the relative interior is contained in the convex hull (approximate the vertices of a small surrounding simplex). Carathéodory now gives the count. Use the square roots of the convex weights in the measurement bras. This is an existence statement, with no efficiency claim for finding these nodes.

An explicit finite alternative works for *any* constellation. For each pair put $u_{ij}=i\pi(b_i-b_j)/(4\|b_i-b_j\|^2)$ and take $w$ to be the sum of three independent signed copies of each $u_{ij}$, with independent fair signs. The characteristic function has a factor $\cos^3$ vanishing at the pair frequency, so completeness and both moment identities persist with cost $M=3\sum_{i<j}\|u_{ij}\|^2$. For this possibly anisotropic law replace (2) by
$\sqrt F\ge[\sqrt{F_0}-\sqrt{m M}]_+$,
where $F_0$ is the unnormalized projected norm squared at $w=0$ after the channel. This follows from the triangle inequality in mean square, a channel isometry, $\sum|v_j|\le\sqrt m$ and $\||w\rangle-|0\rangle\|\le\|w\|$. This variant suffices at fixed $m$ and has a larger error bound. The next finite implementation needs only $m$ outcomes.

For $b_j=b_0+j\Delta$ on a real line use $w_k=i\pi(k-(m-1)/2)/(m\Delta)$, $0\le k<m$, with weights $1/m$. The bras are a Fourier basis up to phases. The same comparison uses $M=\pi^2(1-m^{-2})/(12\Delta^2)$ here as a **base** second moment. The derivative identities need not hold for this Fourier grid. A sharper check for $v=c$ follows in section 3.
## 3. Preparation, error and rate

Conditioned on label $j$, use a classical force in a rotating frame with $\dot b_j(t)=u_j(t)-\kappa b_j(t)/2$, $b_j(0)=0$, $\|u_j(t)\|\le G$. This is the conditional Hamiltonian $i\hbar\sum_j |j\rangle\langle j|\otimes(u_j\cdot a^\dagger-\bar u_j\cdot a)$ and equal vacuum loss on every mode. The record in the leaking field is coherent with amplitude history $\sqrt\kappa\, b_j(t)$. Indeed a time step is a displacement and a beam splitter with reflected amplitude $\sqrt{1-e^{-\kappa\,dt}}$. Taking the limit of their coherent products gives the stated history and its $L^2$ inner products. Known control phases can be included in $v$.

For the path $b_j(t)=t b_j/T$, choose
$T=R/(G-\kappa R/2)$ if $\kappa R<2G$. Keep the endpoint by driving at $\kappa b_j/2$ for any prescribed storage time $\tau$. All these paths have a common temporal shape. They leave the same Gram matrix as records $|\sqrt{\kappa(T/3+\tau)}\,b_j\rangle$. Label dephasing can be modeled by a Poisson projective measurement in the label basis at rate $\Gamma$ with outcome ignored. The no-event probability is $z=e^{-\Gamma(T+\tau)}$. The rest contributes a nonnegative fidelity. We assume ideal readout and displacement at the end of storage. In particular, any nonzero physical controller delay must be included in the model of the hold or the subsequent channel.

With a final vacuum attenuator of intensity transmission $\eta$, the two inaccessible records at $w=0$ have Gram matrix $G(\sqrt K\,b)$. Write $s_j=\langle\psi|\alpha_j\rangle$. Equation (2) gives

$$
 F\ge z e^{-C_d/\Delta^2}\,v^\dagger H v,\qquad
 H_{ij}=\bar s_i s_j G(\sqrt K\,b)_{ij}.                                           \tag{3}
$$

A unit top eigenvector optimizes this certificate. Alternatively set $v=c$ and project both records onto vacuum. The diagonal part of the amplitude is at least $e^{-KR^2/2}/\sqrt Z$ and the modulus of the remaining sum is at most $\delta/\sqrt Z$ by the absolute Gram row bound. This proves (1).

For the explicit real Fourier grid, put $W=\pi/(2\Delta)$, $W<\Delta$, and suppose $(1-\eta)RW\le\pi/2$. The same vacuum projection gives the finite bound

$$
 F\ge\frac z{1+\delta}
 \left[e^{-KR^2/2-W^2/2}\cos((1-\eta)RW)
 -(m-1)e^{-\eta(\Delta-W)^2/2}\right]_+^2 .                                      \tag{4}
$$

Indeed the signal at label $j$ is $D(\alpha_j)|\sqrt\eta w\rangle$ and the loss mode is $D(\sqrt{1-\eta}\,b_j)|\sqrt{1-\eta}\,w\rangle$. For imaginary $w$ and real endpoints the diagonal signal overlap is real, the vacuum projection on the loss mode has phase of modulus at most $(1-\eta)RW$ in radians, and each cross overlap is bounded by the displayed Gaussian. Bound the real part separately for each outcome before averaging with the base weights.

For example $b=(-30,-10,10,30)$, equal coefficient moduli and arbitrary phases, $G=1$, $\kappa=10^{-6}$, $\Gamma=10^{-4}$, $\tau=0$, $\eta=0.99999$ give $\bar n$ within $10^{-6}$ of $499.995$, and both (1) and (4) exceed $0.96$. The script checks the full four-outcome channel on complex phases. These are dimensionless design values.

**Control resources.** A finite label readout with $q$ bras is a $q$-by-$m$ isometry. Complete it to a unitary on the enlarged label and measure a basis. In particular the grid needs only the label Fourier transform and diagonal phases. For $0<\eta<1$ the signal channel for an outcome is exactly realizable by mixing the uncorrected signal with a coherent input of amplitude $\sqrt{\eta/(1-\eta)}\,w$ on the release beam splitter, tracing its other port. This is the displacement covariance of attenuation and follows directly on coherent dyads. Its mean reference cost in photons is $\eta C_d/[(1-\eta)\Delta^2]$ for the radial design and at most $\eta W^2/(1-\eta)$ for the finite grid. The ideal case $\eta=1$ uses a direct force. The conditional force itself is a non-Gaussian resource through its coupling to the label. For a real grid its generator only requires a diagonal label observable with equally spaced eigenvalues coupled to a field quadrature. Preparing the label with adjustable coefficients, holding the modes, and calibrating the force are assumed capabilities. No generation by linear optics alone is asserted.

**Scaling.** Let $R^2=\Theta(\bar n)$, $\eta$ bounded below and $\Delta\to\infty$, for instance fixed nonzero separated rays scaled together. Fixed $d$ gives $\delta\to0$ even for a growing train, e.g. equal weights on $m$ real sites of spacing $m$ centered at zero. For $KR^2,\Gamma(T+\tau),\Delta^{-2},\delta$ small, (1) gives

$$
 1-F=O\left(\Delta^{-2}+\delta+(1-\eta)R^2+\kappa R^3/G
 +\kappa\tau R^2+\Gamma(R/G+\tau)\right).
$$

Here $\kappa R/G$ stays bounded away from two. Choose these terms sufficiently small for any fixed fidelity tolerance. Trace distance is at most $\sqrt{1-F}$. A trial lasts $T+\tau+t_{\rm aux}$ including label preparation, measurement, feedback, release and reset overhead $t_{\rm aux}$. Every trial supplies one ensemble output, so throughput is its reciprocal. With fixed label size, fixed $G$, bounded overhead and bounded storage this is $\Theta(G/\sqrt{\bar n})$. A separate independent flagged device availability $s$ multiplies the rate by $s$. Growing labels require specified control overhead. No wall-clock speedup for implementing large POVMs is assumed.

For $\alpha_j=A x_j$ with fixed distinct $x_j$, $A\to\infty$, $(1-\eta)A^2\to\ell<\infty$, vanishing scaled preparation leakage $\kappa(T/3+\tau)A^2\to0$ and $z\to1$, (3) recovers $\lambda_{\max}[(c_i\bar c_j G(\sqrt\ell\,x)_{ij})]$ by $s_j\to\bar c_j$. The final-loss upper bound for arbitrary incident states was given in [#432](https://github.com/OpenRSI-Foundation/physics-commons/issues/432). Here the same limiting fidelity is attainable without discarding label outcomes. The construction and bounds (1)–(4) do not rely on that upper bound.

## 4. A converse for a force-limited balanced cat

Take two coherent branches starting in vacuum with prescribed endpoints $+R,-R$ on one axis. Allow arbitrary conditional force histories of norm at most $G$, followed by arbitrary measurement of the label and one common displacement for each result, and the same final loss. Keep all outcomes. No access to leaked fields, squeezing, extra branches or further nonlinear gates is allowed in this converse. Use the balanced even cat at $\pm\sqrt\eta R$.

Write $d(t)=b_+(t)-b_-(t)$. At time $s$ before the endpoints, backward integration gives
$\|d(T-s)\|\ge 2[x(s)]_+$, where

$$
 x(s)=R e^{\kappa s/2}-(2G/\kappa)(e^{\kappa s/2}-1),\qquad
 t_*=-\frac2\kappa\log(1-\kappa R/(2G)).
$$

Use the continuous extensions at zero loss. Reachability requires $T\ge t_*$ by the forward bound on each endpoint. On $[0,t_*]$, $x'=\kappa x/2-G\ge-G$, hence $x\ge R-Gs$ up to $R/G$. Opposite maximal drives over the last $t_*$ and zero drive before attain the separation lower bound. With no extra hold, the largest possible modulus of the two record overlap factors combined is

$$
 \lambda_*=\exp\left[-2\kappa\int_0^{t_*}x(s)^2 ds-2(1-\eta)R^2\right]
 \le e^{-2\kappa R^3/(3G)-2(1-\eta)R^2}.                                          \tag{5}
$$

A common displacement leaves the final loss-record separation unchanged. The overlap of any coherent signal with the even cat has modulus at most $B=(1+e^{-\eta R^2/2})/\sqrt2$, since at least one endpoint is at distance at least $\sqrt\eta R$. For any positive label effect $M$, $|M_{+-}|\le\sqrt{M_{++}M_{--}}$. Thus after summing outcomes the diagonal fidelity contribution is at most $B^2$ and the cross contribution at most $2|v_+v_-|\lambda_* B^2$ by Cauchy–Schwarz and completeness. Extra label damping only decreases this upper bound on the cross term. Conversely, on the maximal paths without label noise, $v_\pm=1/\sqrt2$ and (2) give

$$
 e^{-C_d/(4R^2)}(1+e^{-2\eta R^2})(1+\lambda_*)/2
 \le F_{\rm best}\le (1+e^{-\eta R^2/2})^2(1+\lambda_*)/2 .
$$

Here the two signal overlaps at zero correction coincide and the real record overlap is positive. As $\eta R^2\to\infty$ this determines the optimum up to $o(1)$. In particular a fixed positive advantage over $1/2$ requires $\kappa R^3/G=O(1)$ and $(1-\eta)R^2=O(1)$. For $\kappa R/G\to0$, the integral in (5) is asymptotic to $R^3/(3G)$ by rescaling $s$ by $R/G$. Thus the drive loss and final loss have genuinely different resource scales. This is a model-specific obstruction and a matching design, with no universal lower bound on losses of other architectures.
