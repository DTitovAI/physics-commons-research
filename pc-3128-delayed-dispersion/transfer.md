# A fixed-time obstruction to prediction from increasingly many initial moments

Corollary of [delayed phase mixing](delayed.md). Research connection to [PC‑714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714) · 12 December 2026

## Statement

For the viscosity sequence of the primary construction there exist **pairs of probability laws** of smooth bounded initial velocities with all initial spatial joint velocity moments identical through order
$$
 m_j=\lfloor\exp(j^{24})\rfloor .
$$
In particular this order grows faster than any fixed power of $\log(1/\nu_j)$. Yet at the fixed physical time $T=1$ the two expected oscillator energies differ by $\tfrac12\|H\|_2^2+o(1)$, the **entire** limiting initial oscillator energy. The same gap, with the opposite sign, holds for integrated nonlinear export through a common cutoff tending to infinity **below** the diffusive scale. The disparate outcomes arise near the interior time $\tau=1/2$, not in a shrinking interval at zero.

Here energy means kinetic energy per unit volume on the unit torus. The oscillator is the longitudinal component with nonzero $y$ frequency. The total kinetic energy gap has the same limit. The result holds for a fixed common smooth force. Alternatively set that force to zero and use uniform random spatial translation of each initial field to get homogeneous ensembles. One may also lift the unforced profiles to $\mathbb R^3$ and apply an independent uniform simultaneous rotation of coordinates and vectors, preserving the radial energy statements per unit volume and making the ensemble isotropic. Such rotated profiles need not have a common periodic lattice.

## 1. Uniform response to a switch

Multiply the initial transverse velocity in (4) of the primary paper by one scalar $a\in[0,1]$. Keep the longitudinal initial profile identical. For
$$
 a\in[\alpha_j,1],\qquad \alpha_j=\exp(-j^{26}),
$$
all estimates of that paper on the two sides of $\tau$ are uniform in $a$. Indeed (5) can only improve, and in (6) the loss in the exponent is at most $j^{26}=o(LD^2)$ since $LD^2=j^{28}$. The sign and convexity argument in §4 are unchanged. Hence for $T=1$ the oscillator energy tends uniformly to zero on this interval. For $a=0$ the oscillator just evolves by heat. Its energy loss up to time one is at most $\nu\|\nabla U(0)\|_2^2=o(1)$ by the primary estimates. It retains energy $E_*+o(1)$ with $E_*=\tfrac12\|H\|_2^2$. At times strictly less than $\tau$ both behaviors give energy $E_*+o(1)$ uniformly.

## 2. Matching the moments exactly

Write $m=m_j$, $\alpha=\alpha_j$. Take the $m+1$ ordered points $t_i$ obtained by mapping the extrema $\cos(i\pi/m)$ of the Chebyshev polynomial $T_m$ onto $[\alpha,1]$, in descending order. Put $w_i=\prod_{k\ne i}(-t_k)/(t_i-t_k)$. Interpolation gives
$$
 P(0)=\sum_i w_iP(t_i)\quad(\deg P\le m),\qquad
 S=\sum_i|w_i|=T_m\left(\frac{1+\alpha}{1-\alpha}\right).
$$
Indeed $\operatorname{sign}w_i=(-1)^{m+i}$, so applying interpolation to the transported $T_m$ gives the norm identity. Also $S=\cosh(2m\operatorname{artanh}\sqrt\alpha)=1+o(1)$ because $m\sqrt\alpha\to0$. The signed measure $\delta_0-\sum_i w_i\delta_{t_i}$ annihilates all these polynomials. Its positive and negative parts normalized by their common mass $(1+S)/2$ give laws $P_j,Q_j$. The former puts mass $2/(1+S)\to1$ at zero. The latter is supported on $[\alpha,1]$. For small $j$ one may begin the construction later.

Each component at each prescribed spatial point of the initial field is affine in $a$. Thus products at arbitrary spatial point lists of total degree through $m$ have identical expectations **exactly**. The same is true after the optional translation and rotation by conditioning on them. Section 1 gives the claimed energy separation. In the homogeneous unforced model this is a separation in the trace of the one-point second moment. Subtracting spatial means has a negligible effect since the transverse mean is $O(\epsilon)$, the longitudinal mean vanishes, and the rotated ensemble has zero vector mean.

## 3. Accounting for the energy transfer

Project on Euclidean frequencies $|k|\le q_j=Nj^{12}$ with Fourier convention $e^{2\pi i k\cdot x}$. Let $E_{\le q}$ be the projected oscillator energy. Initially
$$
 E_{> q_j}(0)\le C q_j^{-2}\|\nabla U(0)\|_2^2
 \le C q_j^{-2}(e^{3L/4}+N^2 w^{-2})=o(1).
$$
At any $a$ the direct viscous loss in the low band on $[0,1]$ is bounded by $C\nu q_j^2=O(j^{-8})$, since $\|U\|_2$ is bounded by its initial value. In particular $q_j\sqrt\nu=j^{-4}$. By (4) the oscillator has no direct force. Its nonlinear export, with positive sign for loss from the low band, obeys exactly
$$
 \int_0^T \Pi_{q_j}(r)\,dr
 =E_{\le q_j}(0)-E_{\le q_j}(T)
 -\nu\int_0^T\|\nabla P_{\le q_j}U\|_2^2\,dr .
$$
At $a=0$ this export vanishes identically, while uniformly on $[\alpha_j,1]$ it tends to $E_*$ at $T=1$. In the full equation all nonlinear transfer is in the oscillator. The force-only solution has zero $y$ frequency, whereas $b\partial_y U$ always has zero $y$ average, and the transverse velocity has no nonlinear term. Thus the export is also the full nonlinear export. Taking expectations yields the asserted gap. Any rule supplied only the common moments, viscosity, force and cutoff must incur worst-case absolute error at least $E_*/2-o(1)$ on the two ensembles.

**Distinction from [issue 647](https://github.com/OpenRSI-Foundation/physics-commons/issues/647).** The present observation time stays fixed and the number of matched moments grows. These pairs of laws depend on viscosity, and there is no uniform one-third Hölder bound, finite dependence range or strong compactness of the initial profiles. The cutoff moves. The earlier result uses different hypotheses and proves separation at decreasing times. Neither establishes a universal closure for developed turbulence. This corollary is an application of the same new construction, not a third problem being submitted.
