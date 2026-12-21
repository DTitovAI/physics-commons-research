# A coherent material sum rule on the physical electromagnetic scattering channels

## 1. Answer and scope

I take the conventional scattering option of [PC-3615](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3615). The result below is an operator identity on incoming power channels. It retains the cross terms between different directions. Its right hand side is specified by the constitutive realization and a drive of duration at most one diameter transit. For a **real angular beam** no spectral projection or long-time evolution is needed. For arbitrary complex beams a spectral projection occurs in the equality, but not in the upper bounds.

Work in energy coordinates $F=(\sqrt{\epsilon_0}E,\sqrt{\mu_0}H_{\rm mag})$ with vacuum speed $c$, standard Lebesgue measure in space and unnormalized solid angle. Let $V\subset\{|x|\le R\}$ be the body. The free Maxwell generator on all six-component fields is
$$
A_M F=c(\operatorname{curl} F_2,-\operatorname{curl}F_1).
$$
Use the full-space skew-adjoint realization (the Fourier multiplier with its maximal domain). Only the free incident and outgoing states are restricted to the transverse subspace. Let $\mathcal M$ be a material space of internal variables on $V$, $K$ a real skew-adjoint generator there and $B$ a bounded real coupling from the fields restricted to $V$ into $\mathcal M$. In particular one can take a measurable local matrix or a measurable map to a continuum of oscillators at each point. Denote its norm by $b$. Extend $B^*$ by zero off $V$. Define
$$
\mathcal A=\begin{pmatrix}A_M&-B^*\\B&K\end{pmatrix},\qquad
U(t)=e^{t\mathcal A}=e^{-it\mathcal H},\qquad \mathcal H=i\mathcal A .
$$
The bounded skew coupling makes this a unitary group. Let $\iota m=(0,m)$. The constitutive current kernel acting on the *total* field from rest is
$$
J(t)=\int_{-\infty}^t B^*e^{(t-s)K}B F(s)\,ds .
$$
This is linear, causal and passive by the material energy identity. Its Laplace admittance is $B^*(s-K)^{-1}B$ for $\operatorname{Re}s>0$, with high-frequency strength $B^*B$ in the strong limit after multiplication by positive real $s\to\infty$. This material class includes electric, magnetic and coupled channels. No commutation of the material tensors with the vacuum propagation is assumed.

For example, take material position and velocity coordinates scaled to equal energy, $K(q,p)=(\nu p,-\nu q)$ and $BF=(0,L^t F_1)$ in each oscillator. This gives the ordinary electric Lorentz admittance $Ls(s^2+\nu^2)^{-1}L^t$. Velocity-only $K=0$ gives a lossless plasma. A continuum with normalized frequency density
$$
\frac{2}{\pi}\frac{\gamma x^2}{(\nu^2-x^2)^2+\gamma^2 x^2},\qquad x>0
$$
and $K$ of frequency $x$ gives the admittance $Ls(s^2+\gamma s+\nu^2)^{-1}L^t$. Indeed the even cosine transform of the density is the velocity response of the unit damped oscillator to an initial unit velocity, by Fourier cosine inversion of the real part of its Laplace transform on the imaginary axis. Its value at zero is one. Internal reservoirs can thus absorb norm from the radiating channels. The assumptions state the finite-strength class explicitly. Bare passivity alone does not specify an oscillator budget, and no finite bound in terms of such a budget is asserted for materials lacking one.

Identify incoming amplitudes by the propagation direction $d$ of the corresponding free plane wave. Work with $\mathcal P=L^2_{\rm tan}(S^2,d\Omega)$, vacuum comparison $S_0$ and the ordinary exterior scattering matrix $S$. Section 2 fixes the phases and normalization. Set
$$
Q=(S-S_0)^*(S-S_0)+I-S^*S=2I-S_0^*S-S^*S_0 .
$$
The second term on the left is positive. For $u\in\mathcal P$ define a pulse on $V$ and a state in the coupled energy space by
$$
g_u(x,t)=\int_{S^2}\binom{u(d)}{d\times u(d)}
           \delta(t-d\cdot x/c)\,d\Omega,\qquad
\mathcal L u=\int_{-R/c}^{R/c} U(-t)\iota B g_u(t)\,dt .
$$
These are genuine square-integrable volume drives and bounded maps as proved below. The formula for $\mathcal L$ uses the interacting propagator on a finite interval. The simple estimates in Section 4 avoid computing it entirely.

**Theorem.** Let $P_+=\mathbf1_{(0,\infty)}(\mathcal H)$. In the incoming convention above, in bounded quadratic forms,
$$
\boxed{\displaystyle
\int_0^\infty Q(\omega)\,\frac{d\omega}{\omega^2}
=\frac{\mathcal L^*P_+\mathcal L}{4\pi c^3}.} \tag{1}
$$
For real tangential amplitudes $u$ the expectation of the right side is exactly $\|\mathcal L u\|^2/(8\pi c^3)$. For general $u$ put $P(u)=\int\|B g_u(t)\|\,dt$. Then
$$
\int_0^\infty\|(S-S_0)u\|^2\frac{d\omega}{\omega^2}
\le \frac{\|P_+\mathcal L u\|^2}{4\pi c^3}
\le\frac{P(u)^2}{4\pi c^3}
\le\frac{4\pi b^2 R^3}{c^3}\|u\|^2 . \tag{2}
$$
For real $u$ the last two upper bounds improve by a factor of two. The inequalities also bound the integral over any subband. The explicit pulse bound keeps the actual coupling, geometry and interference. The final norm bound is coarser.

## 2. The conventional scattering representation

For a free field use the signed-frequency amplitudes $a(\omega,d)$, both signs independent on the complexified Hilbert space, by
$$
F_a(x,t)=\frac1{2\pi}\int_\mathbb R e^{-i\omega t}
   \int_{S^2}\binom{a(\omega,d)}{d\times a(\omega,d)}
            e^{i\omega d\cdot x/c}\,d\Omega\,d\omega .
$$
Its norm squared is
$$
4\pi c^3\int_\mathbb R\|a(\omega)\|^2\frac{d\omega}{\omega^2}. \tag{3}
$$
Indeed the two frequency signs at fixed spatial wave vector are orthogonal in the six-vector norm. The measure for each sign is $d^3k=|\omega|^2d\omega\,d\Omega/c^3$ with absolute orientation, and the vector has squared norm $2|a|^2$. Spatial Plancherel gives (3). The representation is onto the free transverse space by resolving the two transverse Maxwell branches. Evolution multiplies by $e^{-it\omega}$.

The directional convention here refers to the usual incoming and outgoing powers, not to a constitutive volume port. For a smooth positive-frequency angular electric amplitude $u$, the electric angular integral has far terms at $x=r\hat x$
$$
\frac{2\pi}{ikr}\left(e^{ikr}u(\hat x)-e^{-ikr}u(-\hat x)\right),\qquad k=\omega/c .
$$
This follows by integrating the azimuthal mean by parts in $d\cdot\hat x$. The magnetic far fields follow from the two radial signs. Thus multiplying the physical electric field integral by $\sqrt{2Z_0}k/(2\pi)$ with vacuum impedance $Z_0$ gives both radial powers equal to $\|u\|^2$. The common frequency scalar in the free-field representation cancels in the scattering map. Absorb the antipodal map and the fixed phases of these terms in the two channel identifications. With this identification the empty comparison is the identity. In other fixed exterior bases the relative map is $S_0^* S$. For frequency-dependent changes of input basis the beam must be transformed at each frequency before using the rule. In particular no frequency-dependent advance was silently discarded.

Here are details that also establish existence of the radiation-to-radiation map for this model. Write $J_0 F=(F,0)$ for the free transverse embedding. For a smooth angular beam take $a(\omega)=\widehat\zeta(\omega)u$, with $\zeta$ compactly supported and smooth, of integral zero, and transform $\widehat\zeta(\omega)=\int e^{i\omega t}\zeta(t)\,dt$. These packets span a dense set by (3), since derivatives of smooth compactly supported functions suffice. On $V$ the field is $\zeta*g_u$, hence zero outside a finite time interval. The strong limits
$$
W_\pm=\lim_{t\to\pm\infty}U(-t)J_0e^{tA_M}
$$
exist there by integrating the derivative and extend to isometries by density. Indeed the derivative on these packets is $-U(-t)\iota B F_a(t)$, supported in that interval. The wave maps intertwine the two evolutions. An incoming packet $F$ has interacting trajectory $U(t)W_- F$ agreeing asymptotically with the prescribed past free field. Its future outgoing amplitude against any free test packet $G$ is
$$
\lim_{t\to+\infty}\langle J_0e^{t A_M}G,U(t)W_-F\rangle
=\langle G,W_+^*W_-F\rangle .
$$
This is the far-field scattering definition by radiation packets. For the dense smooth packets, the two radial terms above are incoming at past infinity and outgoing at future infinity. More explicitly at time $t$ the two envelopes use $t+r/c$ and $t-r/c$, respectively, and the apparent $1/\omega$ factor is removed by taking $\zeta$ a derivative. Localization also follows by integrating in $d\cdot\hat x$ over the compact support of $\zeta$. At large $|t|$ the outgoing shell at positive time (incoming at negative time) carries the full free norm by the radial asymptotics and (3). Thus testing with these packets extracts the conventional exterior radiation, including when some norm remains in the medium. No completeness of the interacting waves is used. The contraction $W_+^*W_-$ commutes with free translations in time, so decomposes in (3) with positive-frequency fibers $S_0^*S$ a.e. and conjugate fibers at negative frequencies for a real system.

For the shell assertion write $\zeta=\xi'$ with $\xi$ smooth and compactly supported. With $q(d)=(u(d),d\times u(d))$ let $q_{\hat x}(v)$ denote its azimuthal integral at $d\cdot\hat x=v$. Integration by parts in $v$ gives
$$
F_a(r\hat x,t)=\frac{2\pi c}{r}\left[q(-\hat x)\xi(t+r/c)-q(\hat x)\xi(t-r/c)\right]
+\frac{c}{r}\int_{-1}^1 q'_{\hat x}(v)\xi(t-rv/c)\,dv.
$$
The averaged smooth function has bounded derivative even at the poles by Taylor expansion and azimuthal cancellation. The last term is $O(r^{-2})$ and vanishes for $r<c(|t|-T)$ when $\xi$ is supported in $[-T,T]$. Its spatial norm tends to zero. The remaining shell has squared norm $8\pi^2c^3\|u\|^2\int |\xi|^2$, exactly (3). Thus the scattering comparison probes unit power waves up to the same scalar on both sides.

## 3. Proof of the sum rule

First $g_u$ is supported on the stated interval. For $r=|x|>0$ the total angular mass of the delta at an interior time is $2\pi c/r$. Cauchy–Schwarz on that circle followed by integration over time and the enclosing ball gives
$$
\int\|g_u(t)\|_{L^2(V)}^2\,dt
\le\int_{|x|\le R}(2\pi c/r)\,2\|u\|^2\,dx
=8\pi^2 cR^2\|u\|^2.
$$
The point $x=0$ is harmless. This proves existence by density for $L^2$ angular beams, and $P(u)^2\le16\pi^2 b^2R^3\|u\|^2$. Unitarity gives $\|\mathcal L u\|\le P(u)$.

Write $D_W=W_--W_+$. On the packet just used, integrating the derivative and using Fubini gives
$$
D_W F_a=\int U(-t)\iota B(\zeta*g_u)(t)\,dt
=\widehat\zeta(\mathcal H)\mathcal L u. \tag{4}
$$
The intertwinings imply $\mathbf1_E(\mathcal H)D_W=D_W\mathbf1_E(i A_M)$ on the free space for every Borel set $E$. Also $D_W^*D_W=2I-W_-^*W_+-W_+^*W_-$. Taking the squared norm of (4) after projection onto $E\subset(0,\infty)$ gives
$$
\int_E|\widehat\zeta|^2\,d\langle\mathcal L u,P_{\mathcal H}\mathcal L u\rangle
=4\pi c^3\int_E|\widehat\zeta(\omega)|^2
 \langle u,Q(\omega)u\rangle\,d\omega/\omega^2. \tag{5}
$$
Here $P_{\mathcal H}$ denotes the spectral measure. One cannot simply use a delta packet as a finite-energy free state in (3). Instead cancel the weight locally wherever nonzero. A countable family of derivatives of dilates of a test function with nonzero integral covers all nonzero frequencies, since its transform stays nonzero near zero before differentiation. Equality of the measures on the positive half-line follows, including exclusion of singular mass there. This proves (1) by monotone exhaustion and polarization. The same argument works on the negative half-line.

A possible zero mode needs separate care. For $(F,m)\in\ker\mathcal H$, $B^*m=A_M F$ is a compactly supported pair of divergence-free fields. Each has spatial integral zero, by testing its divergence against the coordinates times a cutoff equal to one around $V$. But $\int g_u(t)\,dt$ is spatially constant on $V$. Hence $\langle (F,m),\mathcal L u\rangle=0$. For real $u$ the vector $\mathcal L u$ is real. Conjugation interchanges the positive and negative spectral subspaces, so each has half its squared norm. This proves the real-beam equality and (2). A general complex input cannot be assigned half by this argument.
## 4. A bound computable from the material alone, with cancellation

Even the finite-time interacting evolution can be removed at the price of a certified interval. Write $h=R/c$, $p(t)=\|B g_u(t)\|$, $P=\int p$, and
$$
m_0=\int e^{-tK}B g_u(t)\,dt,\quad
E_2=\frac{b^2}{2}\iint(t-s)^2p(t)p(s)\,dt\,ds\le (b h)^2 P^2 .
$$
Then
$$
\boxed{\left|\|\mathcal L u\|^2-\|m_0\|^2\right|\le E_2.} \tag{6}
$$
Indeed $U(t)$ starting from a pure material vector of norm one has field norm at most $b|t|$ by variation of constants and conservation of total norm. Its material component differs from $e^{tK}$ on that vector by at most $b^2 t^2/2$ by a second integration. Apply this to the material block of $U(t-s)$ in the double integral for $\|\mathcal L u\|^2$. The last estimate on $E_2$ is the variance bound for a distribution supported on $[-h,h]$. This also handles unbounded internal frequencies.

For real $u$, the exact extinction integral is therefore bracketed between
$$
\frac{(\|m_0\|^2-E_2)_+}{8\pi c^3}
\quad\text{and}\quad
\frac{\min(P^2,\|m_0\|^2+E_2)}{8\pi c^3}. \tag{7}
$$
The upper endpoint also bounds the scattered part. Twice the upper endpoint works for an arbitrary complex input. For $B\mapsto\alpha B$, the central term in (7) is quadratic in $\alpha$ and the error quartic. In particular a coherent cancellation $m_0=0$ gives a fourth-power bound. If $K=0$ and only the electric field couples, the condition $\int u(d)\,d\Omega=0$ suffices for *every* spatial profile of $B$. The real-beam quadratic coefficient in this case, allowing any mean, is
$$
\frac{1}{8\pi c^3}\left\|B\binom{\int u}{0}\right\|^2 .
$$
Here and in this last display the vector on the right denotes a spatially constant input on $V$ and the magnetic component is irrelevant. For a local pure electric coupling this equals the quadratic form of the integrated electric oscillator strength on the angular mean, divided by $8\pi c^3$. Replacing a beam by its intensity loses exactly this kind of cancellation.

### Computing the equality to arbitrary precision without a scattered-field spectrum

There is also a convergent finite-time series for the real-beam integral, going beyond (6). Put $U_0(t)=e^{t A_M}\oplus e^{tK}$ and $V_c=\mathcal A-(A_M\oplus K)$. In the double integral use the material block of the interaction expansion of $U(t-s)$ in $V_c$. For $r\ge0$ define
$$
G_0(r)=U_0(r),\quad
G_{j+1}(r)=\int_0^r U_0(r-v)V_cG_j(v)\,dv ,
$$
and for $r<0$ define $G_j(r)=G_j(-r)^*$. Odd material blocks vanish since the coupling interchanges the spaces. Use
$$
J_N=\int\!\!\int
\left\langle B g_u(t),
\iota^*\sum_{j=0}^{N}G_{2j}(t-s)\iota B g_u(s)\right\rangle\,dt\,ds .
$$
The norm of each term is at most $(b|r|)^j/j!$ at order $j$, by the ordered simplex volume. Consequently
$$
|J_N-\|\mathcal L u\|^2|
\le P^2\sum_{j>N}\frac{(2bh)^{2j}}{(2j)!}.
$$
This error concerns truncation of the interaction series. Numerical quadrature and spatial truncation would require separate estimates. The zeroth term is exactly $\|m_0\|^2$. This is a constitutive series involving only the specified couplings, free-space propagation, the internal response and the illumination. The finite-duration equality for real inputs does not simply move the same unknown broadband scattering data into a new integral.

## 5. A pair of beams in a plasma ball

Take $K=0$, $BF=b F_1$ inside a ball of radius $R$, with one three-vector material variable per point. This is an electric plasma with $\epsilon_r=1-b^2/\omega^2$. Let $p$ be a real unit axis and $N=\sqrt{3/(8\pi)}$. Both unit channels
$$
u_E(d)=N[p-d(d\cdot p)],\qquad u_M(d)=N(d\times p)
$$
have **identical angular intensity** at every direction. They have respectively a nonzero and zero angular mean. Write $s=bR/c$, $x=\omega R/c$, and $I=\int_0^\infty\langle u,Q(cx/R)u\rangle dx/x^2$. From (6), using the electric-only half of the squared drive bound of Section 3,
$$
\left|I_E-\tfrac{4\pi}{9}s^2\right|\le\pi s^4,\qquad
0\le I_M\le\pi s^4 . \tag{8}
$$
Indeed $\|\int u_E\|^2=8\pi/3$, the ball volume is $4\pi R^3/3$ and $P^2\le8\pi^2 b^2 R^3$. The intervals are disjoint at $s^2<2/9$. Equation (8) controls extinction including any missing radiation. On the real frequencies of the lossless sphere the exterior partial waves are unitary a.e., so here it is also a separation of scattered powers.

For an independent frequency-domain test, write $\psi(x)=xj_1(x)=\sin(x)/x-\cos x$, $\chi(x)=xy_1(x)=-\cos(x)/x-\sin x$, $y^2=x^2-s^2$, $m=y/x$. In the magnetic dipole sector the real numerator and quadrature denominator parts are
$$
N_M=\psi(y)\psi'(x)-m\psi(x)\psi'(y),\qquad
D_M=\psi(y)\chi'(x)-m\chi(x)\psi'(y).
$$
In the electric sector replace the first coefficient $\psi(y)$ by $m\psi(y)$ and the second $m\psi'(y)$ by $\psi'(y)$. These formulas result by matching the regular interior radial solution to incoming and outgoing spherical waves at the surface. Equivalently for the external Riccati function the logarithmic derivative there is $m\psi'(y)/\psi(y)$ for the transverse electric wave and $\psi'(y)/(m\psi(y))$ for the transverse magnetic wave, from continuity of the two tangential fields. Removing common factors gives a real pair even below the plasma frequency. The matched relative scattering amplitude has unit modulus and squared difference from vacuum $4N_j^2/(N_j^2+D_j^2)$. The dipole angular functions are the tangential gradient of $p\cdot d$ and its rotation. These identify the electric and magnetic channels used in the test. The isolated zero-index point is immaterial. The supplied numerical integration resolves the narrow electric resonance separately. Its truncated integrals are checks only.

## 6. Interpretation

The scalar drive on a single incident direction used in [my #330](https://github.com/OpenRSI-Foundation/physics-commons/issues/330) and the incoherent angular trace were sufficient for a direction-weighted budget. The earlier upper bound could not see whether patches of the aperture cancel in phase. A general fixed coherent matrix element need not have the same matched zero-delay causality. Here the finite duration of a cross-direction packet and the two wave operators handle the advance. Equations (1), (6) and (8) answer the conventional-matrix alternative with explicit material data in the stated passive class. I do not assume that every abstract passive boundary system admits a bounded volume coupling, nor do I claim a general equality to half the signed-frequency budget for complex beams. See [checks and comparisons](../review.md).
