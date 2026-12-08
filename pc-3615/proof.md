# A directional material sum rule for the conventional electromagnetic scattering matrix

**Denis Titov (DTitovAI) · PC-3615**

## 1. Result and scope

This note addresses the conventional full exterior scattering matrix. Section 4.1 derives the locally isotropic uniform trace from earlier results. The focus here is the directional tensor proof, the real polarization weights and the coherent-beam bound. The trace formula below measures *scattered power plus absorption*. It gives an upper bound on scattered power even for a prescribed coherent input. The proof specifies a material class and also a transfer principle for other materials with a forward extinction sum rule. It does not assert that passivity by itself supplies a finite oscillator strength.

Use SI units, angular frequency $\omega>0$, time dependence $e^{-i\omega t}$ and vacuum speed and impedance $c,Z_0$, so $Z_0\epsilon_0=1/c$. Fix a reference sphere enclosing the object. Use the full space of exterior power channels at infinity, equivalently all vector spherical channels with their fixed reference phases. Write $S_0=S_{\rm vac}$, unitary in the empty system. Set

$$
D=S-S_0,\quad A=I-S^*S,\qquad
Q=2I-S_0^* S-S^* S_0=D^*D+A .
$$

Passivity gives $A\succeq0$. All three operators on the right are defined on physical propagating channels. In particular $D$ retains phase changes even when $S$ is unitary.

Consider a bounded material region $V$ in vacuum with zero magnetic susceptibility and a finite sum of local damped electric oscillators,

$$
\chi(x,z)=\sum_{\ell=1}^q
  \frac{L_\ell(x)L_\ell(x)^t}{\nu_\ell^2-z^2-i\gamma_\ell z},
\qquad M=\int_V\sum_\ell L_\ell(x)L_\ell(x)^t\,dx. \tag{1}
$$

The $L_\ell$ are real bounded matrices supported in $V$, $\nu_\ell,\gamma_\ell>0$. They may vary in space and have null spaces. Use the retarded Maxwell solution with the usual outgoing real-frequency scattering interpretation almost everywhere. This includes piecewise homogeneous lossy dielectrics. No weak-scattering, subwavelength or shape assumption is imposed.

**The all-channel identity is**

$$
\boxed{\displaystyle
\int_0^\infty\frac{\|S(\omega)-S_0(\omega)\|_{\rm HS}^2+
            \operatorname{Tr}(I-S(\omega)^*S(\omega))}{\omega^2}\,d\omega
 =\frac{\operatorname{tr}M}{3c^3}.} \tag{2}
$$

The traces are taken on the *combined* positive operators, never by subtracting two infinite traces. For an isotropic oscillator density $M=m I_3$, the right side is $m/c^3$. Thus at almost every frequency one can select any orthonormal incident channels, even adaptively, and the frequency integral of their **total** scattered power with weight $\omega^{-2}$ is at most this same budget.

There is a finer rule. Identify the incoming channels by the unit propagation direction $d$ and two transverse polarizations, using unnormalized solid angle $d\Omega$. For a bounded measurable, real symmetric positive multiplier $W(d)$ acting on the transverse planes, extend it by zero on the direction $d$. Then

$$
\boxed{\displaystyle
 \int_0^\infty\operatorname{Tr}\big(W^{1/2}Q(\omega)W^{1/2}\big)
               \frac{d\omega}{\omega^2}
  =\frac{1}{8\pi c^3}\int_{S^2}\operatorname{tr}(W(d)M)\,d\Omega.} \tag{3}
$$

An angular multiplier is understood in the direction basis defined below. In any other unit-power basis it is conjugated by the input change of coordinates, possibly frequency dependent. Equation (2) is unchanged by independent input and output reference phases applied consistently to both $S$ and $S_0$.

For a prescribed, frequency-independent coherent angular amplitude $u$ define, on each real transverse plane,

$$
M_d=P_d M P_d\big|_{d^\perp},\quad P_d=I-dd^t,\qquad
B_u=\operatorname{Re}(u u^*)=(\operatorname{Re}u)(\operatorname{Re}u)^t+
(\operatorname{Im}u)(\operatorname{Im}u)^t .
$$

Our single-beam bound is

$$
\int_0^\infty\|D(\omega)u\|^2\,\frac{d\omega}{\omega^2}
\ \le\ \frac{1}{8\pi c^3}
\left(\int_{S^2}\operatorname{tr}
  \sqrt{M_d^{1/2} B_u M_d^{1/2}}\,d\Omega\right)^2. \tag{4}
$$

For $M=mI_3$, a unit beam linearly polarized at each direction, with arbitrary direction-dependent phase and solid-angle support $\mathcal A$, costs at most $m|\mathcal A|/(8\pi c^3)$. For unrestricted polarization the corresponding bound is twice that. These can improve substantially on (2). No assertion of physical saturation is made.

The [photonics tutorial, Eqs. (164)–(169) and Open Question 10](https://arxiv.org/abs/2605.24738) presents the plane-wave extinction rule and asks for a material-dependent conventional-matrix rule. [Han et al.](https://arxiv.org/abs/2608.10427) develop delay-based constraints. Here the causal scalar is the **forward, direction-matched** response. The full unshifted matrix need not be a bounded analytic function of frequency. Sections 2–3 give a derivation of the forward input for (1). Readers using the known isotropic plane-wave rule can go directly to Section 4.

## 2. A matched causal port, including its normalization

Introduce material coordinates $p_\ell$ with polarization $\epsilon_0\sum_\ell L_\ell p_\ell$ and current $J=\epsilon_0\sum_\ell L_\ell\dot p_\ell$. Drive the zero-initial-state Maxwell system for the **scattered** field by

$$
\ddot p_\ell+\gamma_\ell\dot p_\ell+\nu_\ell^2 p_\ell
   =L_\ell^t(E_{\rm sc}+E_{\rm inc}),
\qquad
E_{\rm inc}(x,t)=e\,g(t-d\cdot x/c),
$$

where $e$ is any real unit transverse vector. Regard the incident field as a drive only on $V$. Write $Tg(t)=\int_V e^t J(x,t+d\cdot x/c)\,dx$ where $e^t$ denotes the transpose of the real polarization vector, not an exponential. This exactly cancels the incident travel times in the measured direction.

The free Maxwell propagator has finite speed $c$, the oscillators are local, and the bounded couplings preserve this domain of dependence. For instance iterate Duhamel's formula on finite time intervals with the uncoupled wave and oscillator propagators. Its norm-convergent series preserves the speed cone term by term. A source at $y$ contributing at $(x,t+d\cdot x/c)$ must use the scalar drive at an argument at most $t+[d\cdot(x-y)-|x-y|]/c\le t$. Hence $T$ is causal, including for overlapping delays.

The derivative of the all-space scattered-field energy plus the oscillator energies $\epsilon_0\sum_\ell\int_V(|\dot p_\ell|^2+\nu_\ell^2|p_\ell|^2)/2$ is the real drive work $\operatorname{Re}\int E_{\rm inc}^*J$ minus $\epsilon_0\sum_\ell\gamma_\ell\|\dot p_\ell\|^2$. Integrating first over a finite time interval from rest and using Cauchy–Schwarz gives an $L^2$ bound on all $\dot p_\ell$ by a constant times the space-time $L^2(V\times\mathbb R)$ norm of the drive. The same bound holds for arbitrary volume drives. Passing to the full line by density shows that $T$ is bounded on $L^2(\mathbb R)$ and $\operatorname{Re}\langle g,Tg\rangle\ge0$. The spatial shifts in the readout are the adjoint of those in the input.

Use the Fourier transform $\widehat g(\omega)=\int e^{i\omega t}g(t)\,dt$. The time-translation-invariant port has bounded multiplier $Y_{d,e}(\omega)$, with nonnegative real part and $Y(-\omega)=\overline{Y(\omega)}$. Equivalently this is the current induced by the unit plane wave $e\,e^{i(\omega/c)d\cdot x}$, integrated against its conjugate on $V$. This identification follows also by applying the volume-drive multiplier between the input shift and its adjoint. With peak complex fields the extinction power is $\operatorname{Re}Y/2$ and the incident flux is $1/(2Z_0)$, giving $\sigma_{\rm ext}=Z_0\operatorname{Re}Y$.

For $\xi>0$ use $g_\xi(t)=\sqrt{2\xi}\,e^{\xi t}{\bf1}_{t<0}$. At negative times causality gives $Tg_\xi=Y(i\xi)g_\xi$, where $Y(i\xi)$ is the response to the growing exponential from the remote past. Indeed all earlier inputs have that exponential form, and time translation rescales them. The fields are given by the retarded resolvent at $i\xi$, or by integrating the driven evolution from $-\infty$ against the exponential. Parseval now gives the real identity

$$
 \xi Y(i\xi)=\frac{2}{\pi}\int_0^\infty
        \frac{\xi^2}{\xi^2+\omega^2}\operatorname{Re}Y(\omega)\,d\omega . \tag{5}
$$

Damping supplies the bounded multiplier used here. No unaccounted singular boundary measure is needed.

## 3. The high-frequency coefficient with multiple scattering

Put $\kappa=\xi/c$ and $R_\kappa=(\nabla\times\nabla\times+\kappa^2 I)^{-1}$ in free space. The total field on $V$ for the exponential drive satisfies

$$
E=e\,e^{-\kappa d\cdot x}-R_\kappa \kappa^2\chi(i\xi) E .
$$

The phase here grows in part of space, so an unweighted resolvent estimate alone cannot justify a forward Born limit. The following restricted bound suffices:

$$
\|{\bf1}_V e^{\kappa d\cdot x}R_\kappa e^{-\kappa d\cdot x}{\bf1}_V\|_{2\to2}
   =O(\kappa^{-1}). \tag{6}
$$

To see this, fix $\delta>0$, take $\kappa>2\delta$ and first conjugate with $\alpha=\kappa-\delta$. The Fourier multiplier of the conjugated kernel is

$$
\frac{I+q q^t/\kappa^2}{q^t q+\kappa^2},
\qquad q=p+i\alpha d,\quad p\in\mathbb R^3 .
$$

This follows from the scalar Yukawa kernel $e^{-\kappa|x|}/(4\pi |x|)$ with the distributional operator $I-\nabla\nabla^t/\kappa^2$ applied. The smaller exponential weight permits the Fourier transform, including the contact term. The denominator has real part $|p|^2+\kappa^2-\alpha^2\ge |p|^2+\kappa\delta$ and the numerator norm is at most $2+|p|^2/\kappa^2$. Plancherel bounds the norm by $2/(\kappa\delta)+1/\kappa^2$. Restoring the missing weight on the bounded region costs at most $e^{\delta\,{\rm diam}(V)}$, proving (6).

Since $\kappa^2\chi(i\xi)$ is bounded, a Neumann series for this **weighted** equation gives $e^{\kappa d\cdot x} E=e+O_{L^2(V)}(\kappa^{-1})$. The current for the exponential drive is $\epsilon_0\xi\chi(i\xi)E$. Consequently

$$
\lim_{\xi\to\infty}\xi Y_{d,e}(i\xi)
 =\epsilon_0\lim_{\xi\to\infty}
 \int_V e^t\,\xi^2\chi(i\xi)e^{\kappa d\cdot x}E\,dx
 =\epsilon_0 e^t M e .
$$

In (5) apply monotone convergence. Thus

$$
\int_0^\infty \sigma_{\rm ext}(d,e,\omega)\,d\omega
     =\frac{\pi}{2c}e^t M e. \tag{7}
$$

For a homogeneous isotropic medium this is the familiar oscillator-strength rule with $m=V_{\rm vol}\sum_\ell\omega_{p,\ell}^2$. The argument does not extend (7) unconditionally to a nondispersive ideal contrast at all frequencies.

## 4. From directional extinction to an exterior trace

### 4.1. What already follows from Waterman averaging

In a common multipole frame with the empty-system phases removed, write $\widetilde S=S_0^*S$. In the regular-to-outgoing convention of [Mishchenko, Travis and Lacis, Chapter 5, Eqs. (5.45) and (5.102)](https://www.giss.nasa.gov/pubs/books/2002_Mishchenko_mi06300n/book2_part_ii.pdf), the Waterman matrix $T_{\rm W}$ satisfies

$$
\widetilde S=I+2T_{\rm W},\qquad
\overline{\sigma}_{\rm ext}
=-\frac{2\pi}{k^2}\sum_\alpha\operatorname{Re}(T_{\rm W})_{\alpha\alpha},
\qquad k=\omega/c .
$$

Here the sum ranges over all electric and magnetic multipoles with their azimuthal indices. The bar denotes uniform orientation averaging for unpolarized illumination, equivalently the spherical direction average with the mean of two orthogonal real transverse polarizations for the fixed scatterer. The equivalence follows by rotation of the incident frame relative to the particle. The unpolarized average avoids a choice of circular helicity. With the sign of $T_{\rm W}$ fixed by (5.45),

$$
Q=2I-\widetilde S-\widetilde S^*=-2(T_{\rm W}+T_{\rm W}^*),
\qquad \operatorname{Tr}Q=\frac{2k^2}{\pi}\overline{\sigma}_{\rm ext}.
$$

Only the diagonal sum of the Hermitian part is needed. One can take the increasing sum of the positive $Q$ diagonal in finite multipole cutoffs. The trace-class justification in Section 4.2 applies to (1).

For **locally isotropic** Lorentz material let $\sum_\ell L_\ell L_\ell^t=f(x)I_3$ with scalar susceptibility at every frequency, and $m=\int_V f(x)\,dx$. In the notation of [Yang et al., Eq. (1) and its supporting derivation, DOI 10.1021/acs.nanolett.5b03512](https://www.nanophotonics.org/assets/pdfs/paper267.pdf), the integrated scalar strength is $N_e e_{\rm el}^2/(\epsilon_0 m_e)$ for the full electronic sum. For a prescribed local Lorentz model the corresponding coefficient is $\int_V\lim_{\xi\to\infty}\xi^2\chi_{\rm scalar}(x,i\xi)\,dx=m$. It is this model coefficient that is used here, without identifying a truncated oscillator fit with the full microscopic electron count. The scalar extinction f-sum is $\int_0^\infty\sigma_{\rm ext}\,d\omega=\pi m/(2c)$ for each incident real polarization. It is also the scalar specialization of (7). Nonnegative averaging and substitution give

$$
\int_0^\infty\operatorname{Tr}Q\,\frac{d\omega}{\omega^2}
=\frac{2}{\pi c^2}\int_0^\infty\overline{\sigma}_{\rm ext}\,d\omega
=\frac{m}{c^3}=\frac{\operatorname{tr}M}{3c^3}.
$$

Thus the locally isotropic case of (2) is a consequence of these prior results. No separate priority is claimed for it. A scalar integrated tensor $M=mI_3$ by itself need not mean local isotropy. The tensor proof of (7) in Sections 2–3 supplies the directional coefficient $e^t M e$ for (1) before averaging, including spatially varying oscillator axes. Its uniform average also yields (2), since the spherical unpolarized mean of $ee^t$ is $I_3/3$.

### 4.2. Retaining directional information

The Hilbert space is $L^2_{\rm tan}(S^2,d\Omega)$ with the usual complex power inner product. With $k=\omega/c$, use the incident Herglotz wave

$$
 E_{\rm inc}(x)=C_\omega\int_{S^2}u(d)e^{ikd\cdot x}\,d\Omega,\qquad
 C_\omega=\frac{\sqrt{2Z_0}\,k}{2\pi}.
$$

For smooth amplitudes the outgoing and incoming terms of the integral at $x=r\hat x$ are $(2\pi/(ikr))[e^{ikr}u(\hat x)-e^{-ikr}u(-\hat x)]$. This is stationary phase at the two poles, or follows by integration by parts in $d\cdot\hat x$ after azimuthal averaging. Hence the incoming power is $\|u\|^2$. The incoming identification absorbs the antipodal map and fixed phase. Smooth amplitudes are dense.

At fixed frequency the outgoing field of the incident wave alone is $S_0u$. With the object present it is $Su$. The outgoing scattered power is $\|Du\|^2$, and the absorbed power is $\langle u,Au\rangle$. Their sum is $\operatorname{Re}\int_V E_{\rm inc}^*J/2$ by the two Poynting identities for total and scattered fields. Thus $Q$ is an angular Gram operator for extinction. More explicitly, if $H$ maps $u$ to the unscaled Herglotz wave restricted to $V$ and $Y_V$ is the volume-drive current multiplier, polarization gives

$$
 Q=\frac{C_\omega^2}{2}H^*(\operatorname{Re}_{\rm op}Y_V)H,\qquad
 \operatorname{Re}_{\rm op}Y_V=(Y_V+Y_V^*)/2\succeq0.
$$

This representation is only a derivation of an identity involving the ordinary exterior $S$. The Herglotz map is Hilbert–Schmidt since its kernel is bounded on the finite product region. In particular $Q$ is trace class and its diagonal, in a real unit polarization $e$ at $d$, equals

$$
 Q(d,d)[e,e]=\frac{C_\omega^2}{2Z_0}\sigma_{\rm ext}(d,e,\omega)
 =\frac{\omega^2}{4\pi^2c^2}\sigma_{\rm ext}(d,e,\omega).
$$

There is no diagonal evaluation of an identity delta distribution. The trace of the weighted operator is the squared Hilbert–Schmidt norm of the weighted Gram factor. Equivalently integrate this diagonal against the eigenvalues of $W$ in its real orthonormal eigenframe. Tonelli and (7) prove (3). Taking $W=I$ on the transverse planes and using $\int P_d\,d\Omega=(8\pi/3)I_3$ proves (2).

### 4.3. Transfer condition and scope

For a different medium, impose the following sufficient condition in addition to passivity and the stated forward sum rule. In a fixed separable output Hilbert space $\mathcal K$ (or a measurable field of such spaces), suppose there are jointly measurable transverse column maps $F_\omega(d):d^\perp_{\mathbb C}\to\mathcal K$ with $\int\|F_\omega(d)\|_{\rm HS}^2\,d\Omega<\infty$ at almost every frequency. Require, for the **same** maps, that

$$
J_\omega u=\int F_\omega(d)u(d)\,d\Omega,\qquad
Q=J_\omega^*J_\omega,\qquad
\|F_\omega(d)e\|^2=\frac{\omega^2}{4\pi^2 c^2}
 \sigma_{\rm ext}(d,e,\omega)
$$

for almost every $(\omega,d)$ and every real unit transverse $e$. The last relation identifies the Gram diagonal with the physical plane-wave data. A merely positive integral operator with an almost-everywhere kernel on the product of two spheres would not fix values on its diagonal. In (1) take $F_\omega(d)e=(C_\omega/\sqrt2)(\operatorname{Re}_{\rm op}Y_V)^{1/2}[e\,\exp(ikd\cdot x)]|_V$, with the restriction to $V$ taken before applying the square root. A measurable positive square root follows from bounded functional calculus, for example polynomial approximation on each bounded norm range.

This condition gives the trace by summing squared column norms, and (7) makes the integrated norm finite. In (3), real weights can select an aperture or a linear polarization at each direction. The uniform trace alone cannot recover these budgets. In (4), a fixed coherent beam has cross-direction interference. Section 5 controls this by a norm inequality applied to the columns rather than assuming the beam is an incoherent angular mixture. For example the linearly polarized unit beam supported in an aperture of solid angle $a$ has budget at most $a/(8\pi)$ times the isotropic uniform trace budget. The proof does not recover the full complex off-diagonal kernel. With the same factorization and a forward upper bound in place of (7), the corresponding conclusions are upper bounds.

## 5. Coherent inputs

At each frequency any incident family $U(\omega)$, with its columns the incident beams, satisfying $U(\omega)U(\omega)^*\preceq W$ obeys

$$
 \int_0^\infty\|D(\omega)U(\omega)\|_{\rm HS}^2\,\frac{d\omega}{\omega^2}
 \le\frac{1}{8\pi c^3}\int_{S^2}\operatorname{tr}(W M)\,d\Omega .
$$

Indeed take the trace against $D^*D\preceq Q$. This includes a frequency-dependent orthonormal family with $W=I$. More specifically, the weighted bandwidth of the number of singular values of $D$ at least $\tau>0$ is at most $\operatorname{tr}M/(3c^3\tau^2)$.

For one fixed input one may factor $Q=F_\omega^* F_\omega$ as in Section 4 and regard its columns at direction $d$ as elements of the output Hilbert space integrated over $d\omega/\omega^2$. Denote this column map by $F(d)$. For every real transverse $e$, (7) and the diagonal calculation give

$$
\|F(d)e\|^2=e^t M_d e/(8\pi c^3).
$$

To evaluate a complex $u(d)$, right-multiply the real two-column matrix $[\operatorname{Re}u,\operatorname{Im}u]$ by a proper planar rotation diagonalizing its $M_d$-Gram matrix. This only changes the phase of $u$. The triangle inequality on its rotated columns gives $\|F(d)u(d)\|\le(8\pi c^3)^{-1/2}\operatorname{tr}\sqrt{M_d^{1/2}B_u M_d^{1/2}}$, since the two Gram eigenvalues are the squared singular values of the weighted two-column matrix. Integrate in $d$ and apply the triangle inequality again. The left side before squaring bounds the norm of the combined output, and $D^*D\preceq Q$ gives (4). The integrated columns exist by the finite trace in (2), so the argument extends to all square-integrable $u$.

For $M=mI_3$ the trace of the square root is $\sqrt m\,|u|$ at rank one and at most $\sqrt{2m}\,|u|$ in general. Cauchy–Schwarz gives the stated aperture bounds. Using only the real-polarization sum rule as if it were a pointwise complex matrix equality could miss this distinction. A positive two-by-two matrix with diagonal entries 1 and off-diagonal entries $i,-i$ gives value 1 for real unit polarizations and up to 2 for circular ones.

## 6. Reproduction and limits

[verify.py](verify.py) integrates exterior multipoles of two homogeneous lossy spheres, using the [standard Mie logarithmic derivative recurrences](https://miepython.readthedocs.io/en/latest/07_algorithm.html) with the outgoing sign for the time convention above. On each electric or magnetic channel the vacuum-normalized scattering eigenvalue is $1-2q_\ell$ with $q_\ell$ the corresponding Mie coefficient. The trace sums $4(2\ell+1)\operatorname{Re}q_\ell$ for extinction and $4(2\ell+1)|q_\ell|^2$ for scattered power. The finite frequency window and numerical convergence checks are illustrative. No tail fit is used. A separate finite angular test checks complex polarization and simultaneous inputs. The derivation is analytic.

This result targets the conventional $S$ option in PC-3615. It does not supply impedance sum rules or assert a universal material constant for arbitrary passive black boxes. Using a finite set of measured channels as if it exhausted the trace would be unjustified.
