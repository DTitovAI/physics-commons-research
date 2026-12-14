# A Green–Kubo moment envelope and microscopic tests in disordered fermion chains

Denis Titov (Independent researcher) · PC-2503 · Partial result · Revised for [issue 848](https://github.com/OpenRSI-Foundation/physics-commons/issues/848)

**Scope of the revision.** The general theorem is a spectral lower envelope. Its conversion into a velocity leaves a choice of time scale, and its full input contains the transport spectrum. See the two limitations just after (3). Sections 4 and 5 and [the original appendix](scales.md) are spectral or conditional checks only. A separate [local Hamiltonian calculation](metal.md) proves $D\ge bV^2/\pi$ with sharp constant at every temperature for the charge channel of a half-filled block Anderson chain, in the specified infinite-orbital limit. [The moment calculation](cuts.md) gives a finite-input lower bound on the original $\ell,v$ there as well as their exact low-temperature scales. [Two changes of the Hamiltonian](channels.md) test dilution of heat transport and suppression of charge transfer by detuning. The existence of a general physical many-body velocity in PC-2503 remains open.

## 1. Claim and inputs

For a charge or heat diffusion channel let $b=\hbar/(k_BT)>0$. The construction below uses a static covariance and the thermal Gram matrices of repeated commutators of the current with the Hamiltonian. These determine a current speed $V$ and a time $\ell$ from the worst imbalance of two sets of orthogonalized moments. Define

$$
 v^2=V^2\frac{\ell}{b+\ell}.
$$

**Theorem.** In the scalar Green–Kubo setting specified below,

$$
 D\ \ge\ V^2\ell\ \ge\ b v^2. \tag{1}
$$

For positive finite $D$ the assigned velocity is strictly positive. The construction supplies a lower envelope at *every* positive Laplace parameter. It does not take a measured conductivity or a fitted relaxation time as a separate input. It can require arbitrarily high orders of equilibrium data. It is a channel speed, with no assertion that it is a light-cone or butterfly speed. An example below has the same $D$, $T$ and $V$ but arbitrarily different $v$.

**Physical normalization.** Take the thermodynamic limit first, at fixed order of each moment. Choose one dissipative longitudinal channel, for example particle transport in a decoupled charge channel or energy transport at fixed particle number without thermoelectric mixing. Let $C>0$ be the static variance of its conserved quantity per volume (equivalently the static susceptibility in the dimensionless conjugate field). Use the matching connected total current component $J$. For a conserved particle number $C=k_B T\,\partial n/\partial\mu$ in the grand canonical ensemble. For energy at fixed particle number $C=k_B T^2 c_V$ with heat capacity per volume. Choose ensembles or thermodynamic limits which realize the relevant susceptibility, avoiding zero variance from fixing the observed charge itself. Remove convective contributions if the diffusion law is for a projected channel.

For precision let $d\kappa$ be the finite positive even Kubo current measure divided by $C$ and volume, with the imaginary-time integral averaged over its thermal interval. Assume the usual Einstein / Green–Kubo relation for ordinary diffusion in that channel:

$$
 D=\lim_{s\downarrow 0}\int\frac{s}{s^2+\omega^2}\,d\kappa(\omega).
 \tag{2}
$$

Here time frequencies use the generator $\mathcal L=[H,\cdot]/\hbar$. The integrand is the Laplace transform of $\cos(\omega t)$. In a grand canonical ensemble use a neutral current. The Green–Kubo hypothesis fixes the relation between a transport coefficient and its equilibrium current, without assuming its magnitude. The inequality itself applies to the lower limit in (2). A Drude atom gives infinite (2) and is outside the finite-diffusion question.

**Static metric.** Take the real even current spectrum in the midpoint thermal inner product $\operatorname{Tr}(\rho^{1/2}X^\dagger\rho^{1/2}Y)$, again divided by $C$ and volume. Denote it by $d\nu$. Its moments can be formed directly as Gram entries of $\mathcal L^j J$. For example the even moment of order $2j$ is the squared norm of this operator. Detailed balance gives

$$
 d\nu=\phi(b\omega/2)\,d\kappa,\qquad
 \phi(u)=u/\sinh u,\qquad\phi(0)=1.
$$

Indeed the geometric mean of two Gibbs weights divided by their logarithmic mean gives this factor. Equivalently use the equilibrium KMS spectral calculus. It implies exponential integrability for every exponent less than $b/2$ in frequency, even if the unfiltered moments are not all finite. Also $0\le 1-\phi(b\omega/2)\le c_b\omega^2$ with finite $c_b$, by Taylor expansion and boundedness. Thus using $\nu$ instead of $\kappa$ changes (2) at parameter $s$ by at most $c_b s\int d\kappa$ and preserves the limiting value.

Put $V^2=\int d\nu$ and normalize $d\mu=d\nu/V^2$. If $V=0$, set $v=0$. In what follows $V>0$. The quantity $V^2$ has units of squared length over squared time. It has a kinematic interpretation. If $\dot n_q=-i q J_q$ for a longitudinal density wave (using lattice momentum as appropriate) and the static current covariance is continuous at zero wave number, then $V^2=\lim_{q\to0}\|\dot n_q\|_{\rm mid}^2/(q^2 C\,{\rm Vol})$ in the unscaled midpoint norm. This is the speed determined by the initial curvature of the midpoint density correlator relative to the static charge variance. The factor in (3) discounts it for imbalance of successive commutator norms. Orthogonalize $1,\omega,\omega^2,\ldots$ in $\mu$ with positive leading coefficients. Equivalently run Gram–Schmidt on the thermal commutators. Parity and symmetry of multiplication by $\omega$ give

$$
 \omega P_j=a_{j+1}P_{j+1}+a_jP_{j-1},\qquad
 P_0=1,\quad a_0=0,\quad a_j>0\ (j\ge1)
$$

until any termination. For an infinite sequence define

$$
 w_0=1,\quad w_k=\prod_{j=1}^k(a_{2j-1}/a_{2j})^2,\quad
 r_k=\frac{1}{a_{2k+1}^2 w_k},\qquad
 x_n=\sum_{k=0}^{n-1}r_k,\quad M_n=\sum_{k=0}^n w_k.
$$

Here $x_0=0$. Our equilibrium time and an equivalent dimensionless expression for the speed are

$$
 \ell^2=\inf_{n\ge1}\frac{x_n}{M_n-1},
 \qquad
 \frac{v^2}{V^2}=\frac{1}{1+\sup_{n\ge1}\sqrt{b^2(M_n-1)/x_n}}. \tag{3}
$$

**First limitation, two roles of time.** The Gibbs state and the factor $\phi(b\omega/2)$ in the midpoint measure contain the physical thermal time $b=\hbar/(k_BT)$. Keep these fixed. The explicit time in the interpolation in (3) is arbitrary. For every $b'>0$ one can instead set
$$
 v_{b'}^2=V^2\ell/(b'+\ell),\qquad D\ge V^2\ell\ge b'v_{b'}^2 .
$$
The same strict positivity follows for every finite $b'>0$ when $0<D<\infty$. Also $b'v_{b'}^2$ increases with $b'$, so the tenth-of-$D$ guarantee in [the spectral appendix, §1](scales.md) holds for every $b'\ge b$. The interpolation alone cannot select the Planckian time. By contrast the microscopic bound (A1) fixes the observable $V$ without adjusting it to the trial time. Its sharp constant uses the actual thermal midpoint.

**Second limitation, information in equilibrium data.** The filter $\phi$ is strictly positive at every finite frequency. The full measure $\nu$ determines $\kappa$ by division, and their DC limits agree. Moreover the full moment sequence determines $\nu$ by its exponential moment (analytic Fourier transform in a strip). Thus a complete hierarchy encodes $D$ when (2) exists. Being specified by equilibrium data does not ensure informational independence from transport. Section 5 distinguishes a different question, whether a number formed from those data is a function of $D$ alone. Equation (S8) and its fixed-temperature consequence in [the cut calculation](cuts.md) illustrate that even the asymptotic cuts can recover $D/V^2$. Only the extra physical structure in the examples allows control without reading the whole hierarchy.

Each individual cut uses a finite Gram matrix. The infimum retains early bottlenecks even when later orders compensate them. The definition is made on the infinite-volume moments. Applying it to finite boxes before taking a limit can give zero for purely discrete spectra.

If the spectral support is finite and excludes zero, the chain has even length and ends after an odd polynomial. Set $\ell=0$ (the next even weight formally diverges), which agrees with the vanishing value of (2). The finite-support case with an atom at zero is ballistic. No speed is needed for this regime.

## 2. A sharp envelope from all static cuts

For $s>0$ let

$$
 m(s)=\int \frac{s}{s^2+\omega^2}\,d\mu(\omega).
$$

For an even polynomial $f=\sum_k(-1)^k\sqrt{w_k}\, g_k P_{2k}$ with $g_0=1$ and finite support, $\langle1,f\rangle=1$. Cauchy–Schwarz and the recurrence give

$$
 \frac1{m(s)}
 \le \mathcal E_s(f):=s\|f\|^2+s^{-1}\|\omega f\|^2
 =s\sum_k w_k g_k^2+\frac1s\sum_k\frac{(g_k-g_{k+1})^2}{r_k}.
 \tag{4}
$$

The recurrence cancels the two neighboring coefficients at every odd index when $g_k=g_{k+1}$. This is the elementary discrete string representation. An upper estimate on $1/m(s)$ needs only trial polynomials.

Suppose $\ell>0$ and there is no zero atom. Then $x_n\to\infty$. Otherwise (3) gives $\sum w_k<\infty$. Since $P_{2k}(0)=(-1)^k\sqrt{w_k}$ and the odd values vanish, the $L^2(\mu)$ vector $F=\sum P_j(0)P_j$ would represent evaluation at zero on all polynomials. The finite signed measure $F\,d\mu$ has an exponential moment by Cauchy–Schwarz, so its Fourier transform is analytic in a strip. Its moments coincide with those of the unit mass at zero. Taylor expansion, analytic continuation and Fourier uniqueness give $F\,d\mu=\delta_0$, a contradiction.

Place masses $w_k$ at positions $x_k$. For every $x\ge0$ the cumulative mass away from the origin is at most $x/\ell^2$ by (3). Take

$$
 g_k=\max(0,e^{-s x_k/\ell}-e^{-s x_N/\ell})
$$

and divide by $1-e^{-s x_N/\ell}$ to normalize. Before division, setting $\lambda=s/\ell$, the mass sum in (4) is bounded by

$$
 1+\sum_{k\ge1} w_k e^{-2\lambda x_k}
 =1+\int_0^\infty 2\lambda e^{-2\lambda x}
   \sum_{0<x_k\le x}w_k\,dx
 \le 1+\frac{1}{2\lambda\ell^2}.
$$

On each interval $[x_k,x_{k+1}]$, the squared increment divided by the interval length is at most the integral of the squared derivative. Thus the second sum before the factor $1/s$ is at most $\int_0^\infty\lambda^2 e^{-2\lambda x}\,dx=\lambda/2$. The normalization tends to one. Sending $N$ to infinity gives

$$
 m(s)\ge\frac{1}{s+1/\ell},\qquad
 \int\frac{s}{s^2+\omega^2}\,d\kappa(\omega)
 \ge V^2 m(s)\ge b v^2\quad(0<s\le 1/b). \tag{5}
$$

The first inequality holds for every $s>0$. The inequalities have the trivial lower value zero for $\ell=0$. Taking the lower limit proves (1). No conjecture about smooth large-order growth of $a_j$ is used.

**Finite certificate at nonzero resolution.** Without a hypothesis on the tail one can still set $g_k=(1-x_k/x_n)_+$, supported before $n$. This gives

$$
 m(s)\ge\frac{1}{s M_{n-1}+1/(s x_n)}. \tag{6}
$$

The order $n$ must in general grow as the frequency resolution is refined.

## 3. Why this does not give an identically zero speed

For every $n\ge1$ the reverse cut estimate is

$$
 m(s)\le\frac{1}{s M_n}+s x_n. \tag{7}
$$

Use the exact minimum-energy vector $f(\omega)=s/[(s^2+\omega^2)m(s)]$, for which $\mathcal E_s=1/m(s)$ by integration and $\langle1,f\rangle=1$. Apply Bessel's inequality to its first $n+1$ even coefficients, written as in (4), and to the first $n$ odd coefficients of $\omega f$. These latter coefficients have exactly the same difference rule, by applying the recurrence to the test polynomials. Choose $j\le n$ minimizing $|g_j|=z\le1$. The mass sum is at least $M_n z^2$ and the difference sum at least $(1-z)^2/x_n$, by weighted Cauchy–Schwarz from 0 to $j$ (trivial for $j=0$). Completing the square,

$$
 1/m(s)\ge sM_n z^2+(1-z)^2/(s x_n)
 \ge (1/(sM_n)+s x_n)^{-1}.
$$

If $\ell=0$ in the infinite chain, along some cuts $x_n/(M_n-1)\to0$. As $x_n\ge r_0>0$, $s_n=1/\sqrt{M_n x_n}\to0$ and (7) gives $m(s_n)\le2\sqrt{x_n/M_n}\to0$. Thus a strictly positive lower limit forces $\ell>0$. In particular if ordinary diffusion is finite and nonzero, the lower bound is nonzero at every such state. Conversely, if the lower limit vanishes, (5) forces $\ell=0$.

## 4. Conditional and spectral tests only

This section selects model spectra or assumes channel estimates. It supplies no microscopic derivation for a disordered metal, a Hubbard model or a phonon bath. For independent calculations starting from Hamiltonians see [the elastic scattering test](metal.md) and [the additional channels](channels.md).

**Strong elastic scattering.** For a Drude component $d\kappa=V_{\rm qp}^2 \tau\,d\omega/[\pi(1+\tau^2\omega^2)]$ one has

$$
 v^2\le V^2\le\pi V_{\rm qp}^2\tau/b.
$$

Indeed replacing the denominator inside the integral by one gives this estimate since $\int_{\mathbb R}u/\sinh u\,du=\pi^2/2$ by the odd exponential series. The same upper bound works for a broadened spectrum bounded by the corresponding height. Extra current weight $W$ supported on $|\omega|\ge\Lambda$ adds at most $W\phi(b\Lambda/2)$ to this midpoint estimate. Independently, whenever the actual $D$ scales as $V_{\rm qp}^2\tau$, (1) forces $v/V_{\rm qp}=O(\sqrt{\tau/b})$ even with other bands. The Drude line illustrates the mechanism without assuming it for the theorem. The [quantitative appendix](scales.md) proves the two-sided comparison $U^2\tau/(10b)\le v^2\le U^2\tau/b$ even for the specified family of cutoff lines with $\tau/b\le1/10$. It also examines a vanishing chain link and a diluted channel.

**Approach to localization.** In the normalized thermal Hilbert space write $J=i\mathcal L P+E$ with $\|P\|=P_*$ and $\|E\|=\eta$, allowing the zero choice for $P$. Norms include the division by volume and $C$. Here $P$ can be an approximately bounded polarization. The spectral multipliers of $\sqrt{s/(s^2+\mathcal L^2)}$ and its product with $\mathcal L$ have norms at most $1/\sqrt{s}$ and $\sqrt{s}$, respectively. By (5),

$$
 b v^2\le V^2 m(s)\le(\sqrt{s}\,P_*+\eta/\sqrt{s})^2\qquad (0<s\le1/b).
$$

Hence $b v^2\le4P_*\eta$ if $0<\eta/P_*\le1/b$. For an exact bounded polarization $v=0$. A strictly gapped part of the current can always be written as such a derivative by spectral division away from zero. In particular a part supported on $|\omega|\ge\Lambda$ costs at most its midpoint norm divided by $\Lambda$ in $P_*$. This gives a static smallness mechanism in addition to the general conclusion $v\le\sqrt{D/b}$. The latter holds also for a Hubbard-like channel whose $D$ tends to zero at fixed $T$. We make no assumption that large $U$ alone implies localization or that the susceptibility stays uniformly positive as model parameters vary.

**Many heat carriers with little current.** If $C\ge N C_1$ and the total thermal current variance per volume at the midpoint is at most $J_1^2$, then $v^2\le J_1^2/(N C_1)$. These hypotheses give the corresponding dilution at the covariance level. They have not been derived here for optical and acoustic phonons. More generally if finite-frequency optical currents contribute strongly to the variance, (1) remains valid and a $1/N$ diffusivity at fixed $b$ still forces $v=O(N^{-1/2})$. The variance estimate explicitly uses a bound on the **total** current covariance including cross terms.

**Coupled dissipative channels.** For a finite symmetric Onsager matrix with positive susceptibility, whiten the conserved densities by the inverse square root of their covariance. For each real unit combination $q$ take its current and apply (1), so $q^\top D_{\rm sym}q\ge b v(q)^2$ in these coordinates. In particular this holds along the diffusive eigenvectors. A common scalar velocity $\inf_q v(q)$ can be used without knowing the eigenvectors. When the diffusion matrix is positive definite and finite this infimum is positive. Indeed the midpoint current norm has a positive minimum on the sphere, since zero norm would imply a null direction in (2). The first squared coefficient is uniformly bounded above by the bounded matrix of second moments divided by that minimum squared norm. Thus $r_0$ is uniformly bounded below. If $\ell$ could tend to zero across directions, the cuts of Section 3 would give $s_n\to0$ and a vanishing directional response, contradicting finite-dimensional norm convergence to a positive definite matrix. This extension concerns dissipative diffusion. One must not identify an arbitrary unprojected heat current with an open-circuit thermal coefficient.

## 5. Sharpness, nonequivalence and finite data

These are spectral tests of the theorem. No realization of every Jacobi matrix by a particular local Hamiltonian is needed or claimed.

* If $a_j=a>0$ for all $j$, then $\ell=1/a$. The half-line continued fraction gives $m=1/(s+a^2m)$ by eliminating the first coordinate of the resolvent. Hence $m(0+)=1/a$ and the first constant in (1) is sharp. For fixed $b$, the ratio $D/(b v^2)=1+1/(ab)$ approaches one as $ab$ grows. Such bounded symmetric chains define compactly supported positive even $\mu$ by the spectral theorem. The associated Kubo measure is finite by division by $\phi$.
* Change both $a_1$ and $a_2$ to $K a$ with $K\ge1$, keeping the rest fixed. The two continued-fraction steps $m_{\rm in}=1/(s+a_j^2m_{\rm out})$ cancel at zero frequency, so $D/V^2=1/a$ remains unchanged. However $w_j=1$ and $x_n=(K^{-2}+n-1)/a^2$, giving $\ell=1/(Ka)$. Thus neither the infimum nor the speed is a function of the diffusivity even with $V$ and $b$ fixed.
* Instead change a single even link $a_{2j}=a/K$, arbitrarily far down the constant chain. All moments through degree $4j-1$ are unchanged. A closed nearest-neighbor walk from zero must make at least $4j$ steps to traverse this link and return. The zero-frequency response is reduced by the factor $K^{-2}$ by the same continued fraction. All these spectra lie in $[-2a,2a]$. A prescribed finite segment of these moments alone therefore gives no positive DC lower bound over even spectral measures. This last claim is about the moment class, without imposing microscopic realizability on each extension.

There are useful sufficient conditions for a positive lower bound without evaluating (3) exactly. For example $r_{k-1}/w_k=1/(a_{2k}w_k)^2$. If $a_{2k}w_k\le A_*$ uniformly, then $\ell\ge1/A_*$. This condition allows unbounded recurrence coefficients. For $a_j=\gamma j$, one has $w_k=[\binom{2k}{k}/4^k]^2\le1/(2k+1)$ by induction using $(2k-1)(2k+1)<(2k)^2$. Thus $\ell\ge1/\gamma$. A finite prefix and a proved bound on the rest can likewise be combined directly at the level of the sums.

## 6. Scope and sources

[PC-2503](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2503) permits microscopic or equilibrium data and asks for a lower bound. Equation (3) is an all-order equilibrium definition. It is predictive when the hierarchy can be controlled. It can be expensive and it need not be comparable from below to a conventional propagation velocity. A requirement of finitely many fixed thermodynamic observables, a shared velocity for upper and lower bounds, or a theory predicting $D$ itself would be stronger.

* [Hartnoll and Mackenzie](https://arxiv.org/abs/2107.07802), pp. 67–68, pose the velocity issue and give the three tests. [Delacrétaz](https://arxiv.org/abs/2310.16948), Section 4.1, and [Foini, Kurchan and Pappalardi](https://arxiv.org/abs/2605.19450), discussion of (17), discuss thermal scales and hydrodynamic speeds. We do not assume slow relaxation of a reversible current relative to local equilibration.
* [Wang, Lamann, Steinigeweg and Gemmer](https://arxiv.org/abs/2312.02656) compute diffusion constants using recurrence coefficients with a large-order approximation. [Linz, Wang, Steinigeweg and Gemmer](https://arxiv.org/abs/2502.18095) discuss memory functions in periodic quantum systems. [Pinna, Lunt and von Keyserlingk](https://arxiv.org/abs/2505.00089) analyze tail completion errors and a product formula at zero under growth and convergence hypotheses. [Zhou and Noronha](https://arxiv.org/abs/2609.16559) solve a different, dissipative spin-chain problem. Current recursions, the resolvent identity and the Kubo representation are established methods.
* [Langer, Pruckner and Woracek](https://arxiv.org/abs/2106.07391) provide general estimates for canonical systems including strings. The connection between cumulative string masses and the Weyl function is classical. The proposed spectral contribution is the explicit envelope and its converse for the cut infimum (3). The general inequalities above do not use an inverse theorem. For moving cuts of the microscopic models the supplement uses [Eckhardt, Kostenko and Teschl, Proposition 2.3](https://arxiv.org/abs/1412.0277).
* [PC-444, issue 121](https://github.com/OpenRSI-Foundation/physics-commons/issues/121) and [issue 468](https://github.com/OpenRSI-Foundation/physics-commons/issues/468) address optical and Drude data. The finite-prefix comparison here tests identifiability for a different class of data.
* [Neu and Speicher](https://arxiv.org/abs/cond-mat/9410064) treat the large-orbital disordered resolvents and diffusion. [Peled et al.](https://arxiv.org/abs/1608.02922) distinguish the block Anderson and random-hopping variants. [Chakraborty et al.](https://arxiv.org/abs/cond-mat/0609717) use the midpoint estimator. [Parker et al.](https://arxiv.org/abs/1812.08657) give the solvable recurrence family. [Wu and Sau](https://arxiv.org/abs/2101.05353) study heat transport in complex crystals. The supplements separate these precedents from the proposed inequality, moment limits and suppression laws. We request independent review of correctness and prior art.
