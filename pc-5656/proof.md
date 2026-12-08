# When can a noisy optical reference resolve every coherence?

Denis Titov · Physics Commons PC-5656

## Result

A gated threshold detector yields one bit per pulse. The probability of that bit depends on the setting and on the coherences of the input. Repetitions at different settings determine a density operator. There is no assignment of a classical phase or a wave function to an individual shot.

The main point is an exact noise criterion. Allow unknown shot-to-shot reference gains and phases with a **known joint distribution**. For each required number difference, its phase harmonic must survive *conditionally on the gains* on a set of positive probability. This condition is necessary and sufficient, even if the gains are never recorded on individual shots. The unconditional harmonic and even the mean reference field can vanish. A three-setting example below distinguishes the conditions.

The optical overlap measurement itself is established, in particular by [Tiedau et al.](https://arxiv.org/abs/1708.08463). The issue here is what multiplicative fluctuations do to its information. This differs from smearing by a fixed additive displacement as in phase-space covariant measurements, for which [Kiukas et al.](https://arxiv.org/abs/1204.3188) analyze transform zero sets. The claim is a construction for a calibrated model, with no claim of an XUV experiment or of priority for optical overlap tomography.

## 1. A pulse measurement

Choose $K\ge 1$ known orthonormal wave packets. For example, use the normalized spectra $u_j(\omega)=1_{I_j}(\omega)e^{i\psi_j(\omega)}/\sqrt{|I_j|}$ in disjoint finite windows within the harmonic band, with a fixed polarization and transverse mode. Equivalently use measured orthonormal pulse shapes. Measure the reduced state on those modes relative to a common preparation clock. A calibrated mode selector rejects orthogonal input modes. The gate covers the selected wave packets. Truncation by the actual gate must be included in calibration. A mode whose signal never reaches the detector cannot be reconstructed.

Use a mode-matched coherent reference with independently programmable settings $z_j=\sqrt{x_j}e^{i\theta_j}$. Interfere it with the pulse on a beam splitter. In the observed port let the signal transmissivity of the splitter be $\tau_j\in(0,1)$, path efficiency $l_j$ before it and detector efficiency $q_j>0$. Loss ports are vacuum. A reference amplitude $-z_j/\sqrt{q_j(1-\tau_j)}$ at the second input gives the nominal displacement $-z_j$ at the effective ideal detector. Any known fixed optical phases are absorbed in the settings. Set $\eta_j=q_j\tau_j l_j$. Fluctuations replace $z_j$ by

$$
v_j=R_j e^{i\Phi_j} z_j,\qquad 0<r_-\le R_j\le r_+<\infty .
$$

The vector of errors can have arbitrary dependence between modes, gains and phases. Assume independent preparations, with a common law of the errors independent of the programmed settings and of the signal. A random common delay is represented by mode phases when it acts diagonally on the selected modes. Uncalibrated pulse reshaping and random rotations out of these modes are outside this model. An independent background leaves the gate quiet with known probability $\kappa>0$.

Let $\mathcal L_\eta$ be the product pure-loss channel, $\sigma=\mathcal L_\eta(\rho)$, and $|v\rangle$ the normalized multimode coherent state. The two effects are

$$
E_z=\kappa\,\mathcal L_\eta^*\!\left(\mathbb E[|v\rangle\langle v|]\right),
\qquad I-E_z,\qquad p(z)=\operatorname{Tr}(\rho E_z).
\tag{1}
$$

Indeed, the reference coherent input displaces the attenuated signal. The event of no photons in any mode is the joint vacuum projection. Undoing the displacement gives (1). The detector need not resolve the modes. A shot supplies its chosen setting and a no-click or click. With $z=0$ this measures only an attenuated vacuum probability.

Calibrate $\kappa$ with both ports blocked and $\eta_j$ with known coherent probes and the reference blocked. Their no-click law is $\kappa\exp(-\sum_j\eta_j|\alpha_j|^2)$. Calibrate the joint reference law against a stable, phase-related standard, for example via a monitoring arm with known Gaussian heterodyne noise. In principle the monitor's convolution is invertible because its Gaussian characteristic function never vanishes. Alternatively on a finite model one can calibrate the effects directly with known spanning input states. Finite calibration uncertainty enters the error bound below. An unknown absolute phase origin leaves a gauge ambiguity.

## 2. Necessary and sufficient test

Use multi-indices of occupation numbers. Write $|m|=\sum_j m_j$ for $m\ge0$ and $d=d_+-d_-$ for the componentwise positive and negative parts of an integer vector. Define a finite complex measure on the vector of reference gains by

$$
\nu_d(S)=\mathbb E[1_{\{R\in S\}}e^{i d\cdot\Phi}].
\tag{2}
$$

Allow settings in any nonempty open subset of $\mathbb C^K$. Suppose $\kappa>0$ and $0<\eta_j\le1$ for all $j$.

**Theorem.** The statistics distinguish all states supported on $|m|\le N$ exactly when $\nu_d$ is not the zero measure for every $d$ with $|d_+|,|d_-|\le N$. On the entire Fock space of the $K$ modes the same equivalence holds with every $d\in\mathbb Z^K$. For $N\ge1$, zero efficiency in a mode precludes completeness. The test at $d=0$ is automatic. A nonzero measure means that $\mathbb E[e^{i d\cdot\Phi}\mid R]$ is not almost surely zero. No uniform lower bound on these conditional harmonics is assumed.

**Necessity.** If a required harmonic is absent, take $m=d_-$ and $n=d_+$ and the two pure states $(|m\rangle\pm|n\rangle)/\sqrt2$. Only their cross terms differ. Loss can subtract the same photon counts on the two sides of a matrix unit. Here the supports are disjoint, so only the zero subtraction survives. The cross term becomes the original one times $\prod_j\eta_j^{(m_j+n_j)/2}$. In (1) its expectation vanishes for every setting by (2). A fully erased mode already makes its vacuum and one-photon state indistinguishable.

**Sufficiency.** Consider the difference $X$ of two output states after loss. Put $Q(v)=\langle v|X|v\rangle$ without a factor of $\pi^{-K}$. Its expansion is

$$
Q(v)=e^{-\|v\|^2}\sum_{m,n\ge0} X_{mn}
               \frac{\bar v^m v^n}{\sqrt{m!\,n!}} .
\tag{3}
$$

This is real analytic on $\mathbb C^K$. Treating $\bar v,v$ as independent complex variables gives locally uniform absolute convergence since $|X_{mn}|\le\|X\|$ and the factorial series converge. The upper gain bound gives the same fact after averaging. Equality of probabilities on an open set thus gives equality everywhere. This continuation argument concerns uniqueness with exact data.

Let $Q_d(x)$ be the Fourier coefficient with kernel $e^{-id\cdot\theta}$ and normalized angular measure of $Q(\sqrt x\,e^{i\theta})$. It selects $n-m=d$. The measured difference divided by $\kappa$ has Fourier coefficient
$P_d(x)=\int Q_d(R^2 x)\,d\nu_d(R)$, with products componentwise. On the tube $0<\operatorname{Re}s_j<1$ take the Mellin transform in all intensities, with measure $\prod_j x_j^{s_j-1}dx_j$. Then

$$
\mathcal M P_d(s)=
 \underbrace{\left(\int \prod_j R_j^{-2s_j}\,d\nu_d(R)\right)}_{G_d(s)}
 \mathcal M Q_d(s).
\tag{4}
$$

For convergence, the absolute angular coefficient of the difference is bounded by the angular average for the sum of the two states. For a positive state of trace one that average is the mixture of $\prod_j e^{-x_j}x_j^{m_j}/m_j!$ with probabilities given by the diagonal. Its weighted integral is at most $\prod_j\Gamma(\operatorname{Re}s_j)$ since $\Gamma(m+a)/m!\le\Gamma(a)$ for $0<a\le1$. This also gives holomorphy on the open tube by domination on smaller boxes. Bounded positive gains justify the changes of variables and Fubini's theorem.

If $\nu_d\ne0$, the entire function $G_d$ is not identically zero. On imaginary arguments it is a Fourier transform of a finite measure in $\log R$, which uniquely determines that measure. Thus (4) and zero data force $\mathcal M Q_d$ to vanish on an open set and hence throughout the tube. On a vertical plane this is ordinary Fourier uniqueness for the integrable weighted function in $\log x$. By continuity $Q_d$ vanishes everywhere in the positive orthant. The cutoff excludes all untested differences since vacuum loss never increases the total number. Consequently all angular coefficients vanish for both versions of the theorem. Equation (3), or independent Wirtinger derivatives of $e^{\|v\|^2}Q(v)$ at zero, gives $X=0$.

Finally the input is unique. For the symmetrically ordered characteristic function $\chi_\rho(\xi)=\operatorname{Tr}(\rho D(\xi))$, the vacuum beam splitter gives

$$
\chi_\sigma(\xi)=
 \chi_\rho(\sqrt\eta\,\xi)\exp[-\tfrac12\sum_j(1-\eta_j)|\xi_j|^2].
$$

Division and rescaling recover the Weyl characteristic function everywhere, which determines a trace-class state. On a finite cutoff one can use triangular back substitution instead. This proves the theorem. Neither analytic continuation nor division here promises a stable infinite-dimensional inverse.

## 3. Finite design, flux and precision

For total cutoff $N\ge1$, $D=\binom{K+N}{N}$. Use a Hilbert–Schmidt orthonormal traceless Hermitian basis $H_a$ of the cutoff space. Compress (1) to that space. The real matrix $S_{ja}=\operatorname{Tr}(E_{z_j}H_a)$ maps the coordinates of $\rho-I/D$ to $p_j-\operatorname{Tr}(E_{z_j})/D$.

Under the theorem a nonzero traceless Hermitian kernel element would give indistinguishable states by small perturbations of $I/D$. Thus the rows span dimension $D^2-1$ even in an arbitrarily small open range of allowed flux. There exist $D^2-1$ independent binary settings. This count is minimal for fixed settings since each bit distribution gives one real parameter. Generic choices work because a nontrivial real analytic determinant vanishes only on a null set. For design, sample a pool, pivot on the largest orthogonal row residual until full rank, and check the least singular value. Enlarge the pool or use extra settings when it is small. The input reference energy in units of photons per shot has expectation $\sum_j x_j\mathbb E R_j^2/[q_j(1-\tau_j)]$.

Here is a bound that also applies to a source without a strict cutoff. Write $t_N$ for the photon tail above $N$. With mean signal flux $\bar n$ photons per preparation, $t_N\le\min(1,\bar n/(N+1))$. The normalized cutoff projection $\rho_N$ has trace distance at most $\sqrt{t_N}$ from $\rho$ by projecting a purification (use a trivial bound if $t_N=1$). Each probability changes by at most $\sqrt{t_N}$. Let the operator-norm calibration error of each compressed effect be at most $b$, and let $s_*>0$ be the least singular value of the **calibrated** matrix with $J$ settings. For $M$ independent preparations per setting and failure probability $\alpha$, linear least squares with calibrated offsets followed by Euclidean projection onto density matrices gives

$$
\tfrac12\|\widehat\rho-\rho\|_1
\le\sqrt{t_N}
+\frac{\sqrt{D J}}{2s_*}
\left(\sqrt{\frac{\log(2J/\alpha)}{2M}}+b+\sqrt{t_N}\right).
\tag{5}
$$

Indeed use Hoeffding's inequality and a union bound, the pseudoinverse norm, nonexpansiveness of projection in Frobenius norm and $\|Y\|_1\le\sqrt D\|Y\|_2$. For a calibration guarantee failing with probability $\alpha_c$ add $\alpha_c$ to the failure probability. The numerical example below reports linear inversion before projection.

Some sources of poor conditioning are intrinsic.

* For one mode, $|0\rangle\langle N|$ is attenuated by $\eta^{N/2}$. With fixed gain and independent wrapped Gaussian phase jitter of variance parameter $s^2$, its signal is also multiplied by $\exp(-N^2s^2/2)$. With unit gain the absolute probability separation of the two equal superpositions with opposite signs is bounded by $2\kappa\eta^{N/2}e^{-N^2s^2/2}e^{-x}x^{N/2}/\sqrt{N!}$, maximized at $x=N/2$. A pure random phase uniform over the circle at every gain erases this signal.
* More generally the coherence of $\sqrt{1-f}|0\rangle+\sqrt f\,e^{i\varphi}|1\rangle$ has modulus $\sqrt{f(1-f)}$ and mean photon number $f$. For fixed nonzero contrast factor, resolving it to fixed relative accuracy by the bounded-probability estimate costs order $1/f$ preparations as $f\to0$. Resolving a population of order $f$ against a fixed noisy background by the same estimate costs order $1/f^2$. These are sufficient scalings for these estimators.

## 4. A solvable noisy reference

Take one mode, $N=1$, and draw $(R,\Phi)$ as $(1,0),(2,\pi),(3,0)$ with probabilities $1/4,1/2,1/4$. Both $\mathbb E e^{i\Phi}$ and $\mathbb E R e^{i\Phi}$ are zero. At $x=\log2$ set

$$
(A,B,C)=\mathbb E[e^{-xR^2}(1,R^2,R e^{i\Phi})]
          =(321,521,131)/2048 .
$$

For the three angles $\theta_j=2\pi j/3$, $0\le j<3$, the no-click probabilities are

$$
p_j/\kappa=A+\eta(xB-A)\rho_{11}
       +2\sqrt{\eta x}\,C\operatorname{Re}(e^{i\theta_j}\rho_{01}).
\tag{6}
$$

Here $xB-A>0$ since $\log2>2/3$. Averaging (6) determines $\rho_{11}$. Multiplying by $e^{-i\theta_j}$ and averaging gives $\sqrt{\eta x}\,C\rho_{01}$. For per-setting probability errors at most $\epsilon$, the respective errors are at most $\epsilon/[\kappa\eta(xB-A)]$ and $\epsilon/[\kappa\sqrt{\eta x}\,C]$. If the sign instead has equal probabilities independently at each gain, the same two marginal distributions give $C=0$ at every intensity. This second instrument is blind to the coherence.

For two modes with the same fluctuating multiplier on both, $N=2$ and $(\eta_1,\eta_2)=(0.8,0.6)$, the local simulation obtains rank 35 with 35 settings. Making the common sign independent of the gain drops the rank to 19. Indeed the six basis states then split into even and odd sectors of sizes four and two, allowing at most $4^2+2^2-1=19$ real trace-fixed parameters. The simulation also tests complete loss of one mode. The ranks are numerical checks. Equations (2)–(4) are the proof.

## 5. Experimental scope

The selected modes, phase locking to preparation, calibrated joint fluctuations and suppression of out-of-mode photons are physical requirements. In particular, it is insufficient to know the marginal phase and intensity histograms separately. This construction concerns a phase-sensitive outcome on each gate and tomography over repeated preparations. It does not demonstrate a mode selector, a coherent reference source at arbitrary harmonic order or a direct readout of a fluctuating single pulse's density operator. The ultrafast context includes [Azzolin et al.](https://arxiv.org/abs/2608.00153), [Even Tzur et al.](https://arxiv.org/abs/2502.09427) and [Ma et al.](https://arxiv.org/abs/2610.30005).
