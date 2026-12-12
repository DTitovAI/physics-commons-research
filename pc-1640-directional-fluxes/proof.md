# A forced guide-field solution with explicit joint spectral and directional flux laws

Denis Titov (DTitovAI) · 12 December 2026 · Local draft for PC‑1640 · Developed with OpenAI Codex

## 1. A stationary family and its forcing

We give a restricted prediction with nonzero transfer in both coordinates at arbitrarily small positive viscosity. Consider incompressible magnetohydrodynamics with velocity $v$, magnetic perturbation $b$ in velocity units, and a constant guide field $B$. Use equal viscosity and magnetic diffusivity $\nu$. Write $z^\pm=v\pm b$. The equations for the fluctuations are
$$
 (\partial_t\mp B\cdot\nabla)z^\pm+(z^\mp\cdot\nabla)z^\pm
 =-\nabla p+\nu\Delta z^\pm+f^\pm .
$$
Use $2\pi$ periodic profiles, either on the torus or lifted to all space. Average energies per unit volume. Write $B/|B|=(a,b_0,c)$, with $0<|b_0|<1$, and set $X=x+B_x t$, $Y=y+B_y t+\gamma$ with $\gamma$ a uniform phase. Take independent circular complex Brownian noise with $\mathbb E|dW_t|^2=dt$. The prescribed forcings are
$$
 f^-=F\cos Y\,e_1,\qquad f^+dt=\sigma e_3\operatorname{Re}(e^{iX}dW_t),
 \qquad F,\sigma>0.
$$
All forcing is at unit wave number. The amplitudes, guide field and forcing law are independent of viscosity. Set
$$
 z^-=U(Y)e_1,\qquad z^+=e_3\operatorname{Re}(e^{iX}w(t,Y)),\quad
 U(Y)=A\sin(Y+\delta),\quad
 A=\frac{F}{\sqrt{4B_y^2+\nu^2}},\quad
 (\cos\delta,\sin\delta)=\frac{(2B_y,\nu)}{\sqrt{4B_y^2+\nu^2}} .
$$
Both fields are divergence free. The feedback from $z^+$ to $z^-$ vanishes and the other nonlinear term is transverse with zero divergence. Pressure may be taken constant. The equation for $U$ is $2B_y U'-\nu U''=F\cos Y$. In the shifted coordinate $y'=Y+\delta$, renamed $y$ below, the other equation is exactly
$$
 dw=[\nu(\partial_y^2-1)-i A\sin y]w\,dt+\sigma\,dW_t .
 \tag{1}
$$
The forcing has constant spatial profile in this envelope. The deterministic semigroup $S_\nu$ has $L^2$ norm at most $e^{-\nu t}$ by the energy identity, using circle probability measure. Use the stationary stochastic convolution from $-\infty$ with this semigroup. It has finite variance and the energy identity below gives finite mean squared gradient for each $\nu>0$. Higher regularity at fixed viscosity follows by splitting the semigroup at time one and parabolic smoothing, using the smooth constant forcing profile at short times. The solution is selected within this invariant family. No attraction of general initial conditions is assumed.

Translations in $x$ preserve the law by circular symmetry. Translations in $y$ preserve it by uniform phase. Translation of time combines stationarity, a common phase shift in $X$ and a shift in $\gamma$, preserving the joint law. If full axial symmetry is desired, in the lifted whole-space model apply one additional independent common Haar rotation about $B$ to the fields and the forcing. The guide field and the directional spectra are unchanged. This randomization need not preserve a fixed lattice.

## 2. Exact prediction at finite viscosity

Use total fluctuation energy $(|z^+|^2+|z^-|^2)/4$. Put $u(\tau)=S_\nu(\tau)1$, let $u_n$ be its Fourier coefficients, and put $\mathcal I=\sigma^2/8$. The conjugate pair $\pm(1,n,0)$ has stationary energy and dissipation
$$
 E_n=\mathcal I\int_0^\infty |u_n(\tau)|^2\,d\tau,\qquad
 D_n=2\nu(1+n^2)E_n .
 \tag{2}
$$
This follows by Itô isometry and spatial averaging of the real carrier. The minus field supplies a further atom of energy $A^2/8$ at $\pm(0,1,0)$, with forcing and dissipation exactly balanced there. The nonlinear transfer of the minus field is zero. Thus the joint energy measure of the plus field assigns mass $E_n$ at
$$
 k_\parallel(n)=|a+b_0 n|,\qquad
 k_\perp(n)=\sqrt{1+n^2-(a+b_0n)^2}.
 \tag{3}
$$
These are folded parallel frequencies. To use signed frequencies split each atom equally between the two signs. The minus atom lies at $(k_\perp,k_\parallel)=(\sqrt{1-b_0^2},|b_0|)$. The joint measure can be binned without postulating an angular spectrum.

By the per-mode stationary balance the net nonlinear input to atom $n$ is $D_n-\mathcal I{\bf1}_{n=0}$. The energy identity for $u$ gives $\sum D_n=\mathcal I$. For either coordinate $i$ the exact outward flux at $K\ge1$ is
$$
 \Pi_i(K)=\sum_{k_i(n)>K} D_n .
 \tag{4}
$$
For smaller $K$ subtract $\mathcal I{\bf1}_{k_i(0)>K}$ from the right hand side. For any $K$ the transfer term here includes only the advection by $z^-$. The guide-field term does not move energy between frequencies. The $n\mapsto n\pm1$ couplings generally change both components in (3).

For controlled computation define $P_N$ by $|n|\le N$, $u^N$ by (1) without noise, Galerkin projected from 1, and $R(\tau)=\|(1-P_N)i A\sin y\,u^N(\tau)\|_2$. Uniformly on sets of mode indices the error in the integral in (2) up to $T$ is bounded by $2\int_0^T(T-s)R(s)\,ds$, before the factor $\mathcal I$. This follows by contractivity, Duhamel and the difference of two squares. The uncomputed energy integral costs at most $e^{-2\nu T}/(2\nu)$. For the dissipative integral let $e=u-u^N$. Its energy inequality gives $2\nu\int_0^T\|e\|_{H^1}^2\le(\int_0^T R)^2$ by $\|e(s)\|_2\le\int_0^sR$. Both dissipative norms of $u,u^N$ are at most one after including $2\nu$ inside the squared norm. Thus the normalized error for (4) is at most $2\int_0^T R+e^{-2\nu T}$. For each fixed $\nu$ one first chooses $T$, then $N$. On finite intervals $R$ tends to zero since only the two boundary modes enter, and the energy bound controls their integrated square by $1/(2\nu(1+N^2))$. These are analytical truncation bounds; time quadrature requires its own error control.

## 3. Dissipation profile in the small-viscosity limit

Let $\ell=(A/\nu)^{1/3}\to\infty$ and $\omega=\nu\ell^2=A/\ell$. The probability measure placing mass $D_n/\mathcal I$ at $n/\ell$ converges weakly to the law of
$$
 \xi=-r\cos y,\qquad
 dP=\frac{dy}{2\pi}\,2r^2\cos^2 y\,e^{-2r^3\cos^2 y/3}dr,\quad r>0 .
 \tag{5}
$$
In particular no exceptional mass survives at zero scaled frequency. We prove this without uniform estimates for the latest times near the shear extrema.

Put $V(r)=u(r/\omega)$, solving $\partial_r V=\ell^{-2}(\partial_y^2-1)V-i\ell\sin y\,V$. For every fixed $R$,
$$
 \sup_{0\le r\le R}
 \|V(r)-e^{-i\ell r\sin y} a_r(y)\|_2\le C_R/\ell,
 \qquad a_r(y)=e^{-r^3\cos^2 y/3}.
 \tag{6}
$$
Substitute the trial function. Its real amplitude derivative cancels the term $-r^2\cos^2 y\,a_r$. Remaining terms after removing the phase have combined norm bounded by
$\ell^{-1}r(\|a_r\|_2+2\|a'_r\|_2)+\ell^{-2}(\|a''_r\|_2+\|a_r\|_2)$, where primes are $y$ derivatives. Integrate by contractivity to obtain (6).

The Fourier probability-weighted measure $\sum |V_n(r)|^2\delta_{n/\ell}$, of mass at most one, converges at fixed $r$ to the pushforward of $|a_r|^2dy/(2\pi)$ by $-r\cos y$. Indeed its characteristic function is the correlation with the translate by $s/\ell$. In (6) the phase difference tends to $-sr\cos y$, and the amplitude product tends to $|a_r|^2$. The convergence of characteristic functions including mass proves the assertion.

Against any continuous compactly supported test $g$, the dissipation measure over $0\le r\le R$ integrates
$$
 2\int_0^R\sum_n |V_n(r)|^2(\ell^{-2}+(n/\ell)^2)g(n/\ell)\,dr.
$$
Bounded convergence gives the part of (5) up to $R$. The total omitted mass at later times is exactly $\|V(R)\|_2^2$, which converges to $\int |a_R|^2dy/(2\pi)$. This tends to zero as $R\to\infty$ by domination. Equivalently the density in (5) has total mass one since its $r$ factor is the negative derivative of $e^{-2r^3\cos^2 y/3}$ for almost every $y$. Vague convergence of probabilities to a probability is weak convergence, proving (5).

## 4. Two fluxes, one spectrum and the critical-point correction

Define $d_\parallel=|b_0|$, $d_\perp=\sqrt{1-b_0^2}$. For either direction and any $x>0$, (3)–(5) give
$$
 \lim_{\nu\downarrow0}\frac{\Pi_i(d_i\ell x)}{\mathcal I}
 =H(x)=\int_0^{2\pi}\exp\!\left[-\frac{2x^3}{3|\cos y|}\right]\frac{dy}{2\pi}.
 \tag{7}
$$
Indeed integrate (5) above $r=x/|\cos y|$. The limiting measure has no atom at either cutoff boundary. Convergence is uniform in the nonnegative rescaled cutoff for $K\ge1$ by monotonicity and continuity of the limiting distribution including at zero. Hence every $1\le K=o(\ell)$ gives asymptotic flux $\mathcal I$ in both directions. Distinct $d_i$ give different cutoff curves at the same scaled wave number. Both fluxes count much of the same transfer and must not be added.

There is a logarithmic correction as $x\downarrow0$ **after** the viscosity limit:
$$
 1-H(x)\sim\frac4{3\pi}x^3\log(1/x^3).
$$
To see it set $b=2x^3/3$ and integrate $1-e^{-b/c}$ against $2/(\pi\sqrt{1-c^2})$ on $0<c<1$. The interval up to $b$ contributes $O(b)$. Above it the linear term gives $(2/\pi)b\log(1/b)+O(b)$, with the integrated quadratic remainder $O(b)$. This is not an estimate of the correction at a viscosity-dependent $x$.

For continuous $g$ of compact support away from the origin the joint spectrum has the limit
$$
 \lim_{\nu\to0}\frac{\omega}{\mathcal I}\sum_n E_n\,
 g(k_\perp(n)/\ell,k_\parallel(n)/\ell)
 =\int\frac{g(d_\perp|\xi|,d_\parallel|\xi|)}{2\xi^2}\,dP .
$$
This follows by dividing the mass in (5) by $2(\ell^{-2}+(n/\ell)^2)$ before the limit. No convergence of that quotient at zero is needed.

This is a forced, spatially homogeneous, anisotropic exact solution with a nontrivial range of energy transfer. The shear is maintained externally, with only one Elsasser field feeding the other. Its spectral measure is supported on frequency lines before rotations. The calculation does not describe a generic interacting MHD turbulent state, infer its stability, or justify a universal dissipation scale. The flux limit and the finite-viscosity prediction are partial results for the stated family.

## Sources

[PC‑1640](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1640) cites [Cascades and transitions in turbulent flows](https://arxiv.org/abs/1808.06186). [Anisotropic fluxes and nonlocal interactions in MHD turbulence](https://arxiv.org/abs/0708.0765) motivates separate directional diagnostics. [Bedrossian and Coti Zelati](https://arxiv.org/abs/1510.08098) study enhanced dissipation for shear and small noise. [Bedrossian, Coti Zelati and Glatt-Holtz](https://arxiv.org/abs/1505.07356) study invariant measures in the passive-scalar setting. [Batchelor spectrum at fixed Reynolds number](https://arxiv.org/abs/1911.11014) is a different forcing and mixing regime. The present input is fixed, and (5) weights dissipation after averaging over packet ages.
