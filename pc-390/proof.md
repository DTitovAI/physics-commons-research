# Nodeless pilot-wave mixing and an obstruction at arbitrarily high mode count

[PC-390](https://openrsi.foundation/openrsi-physics/#commons/p/PC-390) concerns relaxation of an ensemble transported by Schrödinger's guidance velocity to the Born distribution at a fixed spatial resolution. We give opposite exact constructions. One is an isolated unitary system with a prescribed **time-periodic scalar potential** on a flat three-torus. The other uses the **time-independent free Hamiltonian** on a flat two-torus. The former mixes without nodes. The latter shows that no mode count, by itself, guarantees relaxation even for almost every choice of phases in a given spectral family. No statement about typicality over all choices of spectra follows. Logarithms are natural.

## A positive periodic wave with a mixing one-period map

Let $F$ be the time-one map of one of Fayad's smooth positive mixing time changes of an irrational translation flow on $\mathbb T^3$. It is smoothly isotopic to the identity and preserves a probability $\mu_0$ with smooth strictly positive density. We use two identified mathematical inputs: [Fayad, 2002](https://www.cambridge.org/core/journals/ergodic-theory-and-dynamical-systems/article/abs/analytic-mixing-reparametrizations-of-irrational-flows/7875D0E4D42484BDB1077EC22C305495), and [Abdelgalil and Georgiou, arXiv:2609.06180v3, Corollary 3](https://arxiv.org/html/2609.06180v3). The latter is a preprint. Its corollary gives **exact** realization of $F$ on the flat torus as the endpoint of a piecewise smooth potential flow, not only approximation by such flows.

Denote this isotopy by $F_s$, $0\le s\le1$, with Eulerian velocity $\nabla\alpha_s$. On each of the finitely many smooth segments reparameterize time by a smooth increasing step, flat at both endpoints (constant collars are also possible). The new velocity potential is $\dot u(s)\alpha_{u(s)}$. This leaves the endpoint map unchanged, makes all joins smooth, and gives zero velocity and potential on collars of 0 and 1. We can choose an additive constant of the potential on each segment. Let $R_s^2 dx=(F_s)_*\mu_0$, $S_s=m\alpha_s$, and prescribe the real scalar potential

$$V=-\partial_s S-\frac{|\nabla S|^2}{2m}+\frac{\hbar^2}{2m}\frac{\Delta R}{R}.$$

All functions are smooth. $R$ is strictly positive with positive minimum on this compact spacetime period. On the first and last collars the densities coincide because $F_*\mu_0=\mu_0$, and $S=0$ there. Extend periodically in time. Continuity of $R^2$ with velocity $\nabla S/m$ gives the imaginary part of the Schrödinger equation for $\psi=R e^{iS/\hbar}$, and the displayed potential gives the real part. Its guidance map at time $n+s$ is $F_s\circ F^n$. Thus the stroboscopic map is mixing in its invariant Born measure with no zeros of the wave function anywhere. The prescribed drive is fixed in advance and does not depend on the actual nonequilibrium ensemble.

**Coarse relaxation at all real times.** For any initial ensemble $f\,d\mu_0$, $f\ge0$, $\int f\,d\mu_0=1$, the mass error in a cell $C$ at $n+s$ is

$$\int(f-1)[1_{F_s^{-1}C}\circ F^n]d\mu_0.$$

Take any fixed finite partition with positive-volume cells and boundaries of volume zero. For fixed $s$ the error tends to zero by mixing (truncate $f$ first if necessary). This holds uniformly in $s\in[0,1]$: the cell indicators $1_{F_s^{-1}C}$ form a compact subset of $L^1(\mu_0)$ by continuity of the isotopy and the null-boundary assumption. For bounded $f$ use a finite net and invariance of $\mu_0$ under $F$; for general $f$ the truncation error is uniformly bounded by its $L^1$ tail. Every Born cell probability has a positive minimum over the period, so convergence of all cell masses implies the coarse relative entropy tends to zero. The periodic drive has a clock phase; it is the return map that is mixing, while the entropy limit just proved holds in continuous time.

### An autonomous variant with a stated change of geometry

There is also a stationary example without the gradient-steering preprint if one allows a curved configuration metric. Write Fayad's flow as $\dot x=f(x)\omega$, $f>0$, with invariant probability proportional to $dx/f$. Use period-one coordinates and any integer covector $k$ with $k\cdot\omega>0$. Choose a constant flat metric $g_0$ with $(2\pi\hbar/m)g_0^{-1}k=\omega$. Such a positive symmetric matrix exists: in a basis with first vector parallel to $k$, prescribe the first column with positive diagonal entry and take a sufficiently large positive transverse diagonal block. Put $g=f^{-1}g_0$ and $R^2=C f^{1/2}$ in dimension three. Then $R^2dV_g\propto dx/f$. The smooth wave $\psi=R\exp(2\pi i k\cdot x-iEt/\hbar)$ has guidance velocity $f\omega$. Its stationary continuity equation holds, and the real potential

$$V=E-\tfrac12m|f\omega|_g^2 + \tfrac{\hbar^2}{2m}\Delta_g R/R$$

makes it an eigenfunction of the time-independent Laplace–Beltrami Schrödinger Hamiltonian. Only the exponential of the winding phase must be single-valued. The mixing of this flow and the strict positivity of $R$ are exact. This variant uses a nonflat configuration metric. It does not supply an autonomous mixing example for the ordinary flat kinetic operator.

## Static flat examples with a positive residue for every choice of phases

Use $\mathbb T^2$ with periods $2\pi$, normalized Haar area, and $H=-\hbar^2\Delta/(2m)$. For any integer $M\ge2$ choose

$$\psi_t=c_0+\sum_{j=1}^{M-1}c_j\cos(k_jx)e^{i\ell_j y-iE_jt/\hbar},\qquad E_j=\tfrac{\hbar^2}{2m}(k_j^2+\ell_j^2).$$

For instance $k_j=j$, $\ell_j=j^2+1$ give distinct positive energies. Take all amplitudes nonzero with $|c_0|>\sum_{j\ge1}|c_j|$ and normalize the wave. It stays uniformly nonzero for all choices of phases. Its dependence on the two coordinates does not factor. Reflection in $x$ makes the normal current vanish along $x=0$ and $x=\pi$. The smooth guidance flow preserves the two half-tori; their Born masses are always $1/2$.

Give the initial ensemble density ratio to the Born measure the values $1+\delta$ and $1-\delta$ on the two halves, $0<\delta<1$. Equivariance transports exactly those same two values at every time. On any partition that resolves the two halves, coarse and fine relative entropies coincide for all $t$:

$$H_*=\tfrac12[(1+\delta)\log(1+\delta)+(1-\delta)\log(1-\delta)]>0. \tag{1}$$

The initial ratio has no subcell structure, and the Born density itself can be made arbitrarily nearly constant by dominance of the constant mode. At $\delta=1/2$, (1) is about $0.130812$ nats. For arbitrary cell offsets with diameter at most $\epsilon\le\pi/2$, the entropy loss in coarse-graining is at most $\delta^2\|\psi_t\|_\infty^2\epsilon/[(1-\delta)\pi]$. Indeed only straddling cells contribute: their Haar area is at most $2\epsilon/\pi$, and the conditional Jensen gap for $z\log z$ is at most $\delta^2/[2(1-\delta)]$, using its second derivative $1/z$ on the ratio interval. Thus the residue survives a small grid misalignment. There is no universal mode-count threshold or vanishing-residue law depending only on $M$ and cell width across the stated Hamiltonians and mode selections.

## A quantitative bound after the exact symmetry is broken

Add odd modes $d_j\sin(k_jx)e^{i\ell_j y-iE_jt/\hbar}$, retaining a strictly dominant constant; use the coefficients of the **normalized** wave. Let $A=|c_0|+\sum|c_j|+\sum|d_j|$ and $B=\sum |k_jd_j|$. Put $S=\{0<x<\pi\}$ and $p=\mu_0(S)$, where $\mu_t$ is the Born measure. Start with density ratio $1+\delta(1_S-p)$, $0<\delta<1$. The excess $D(t)=\rho_t(S)-\mu_t(S)$ obeys

$$D(0)=\delta p(1-p),\qquad |D(t)-D(0)|\le\delta (\hbar/m)ABt/\pi. \tag{2}$$

Indeed the density ratio is transported and differs from one by at most $\delta$. The excess flux across either interface is bounded by $\delta$ times the absolute Born current there. The even modes have zero normal derivative and the odd part has normal derivative at most $B$. Including both interface lengths and the normalized Haar factor gives (2). The flux estimate also holds for the step preparation by approximation by bounded smooth initial ratios and passage to the transported measures. On grids resolving $S$, Pinsker's inequality gives

$$\bar H(t)\ \ge\ 2\delta^2\left[p(1-p)-(\hbar/m)ABt/\pi\right]_+^2.$$

In particular the time to lose half of the initial excess is at least $\pi m p(1-p)/(2\hbar AB)$ when $B>0$. Weak odd contributions to the same energy eigenspaces can be chosen with arbitrarily small nonzero $B$ at fixed $M$ and grid. This controls a finite-time obstruction after breaking reflection, without asserting that the perturbed flow is permanently confined.

## Prior work and what remains open

Coarse-grained pilot-wave entropy, incomplete relaxation, finite- and long-time trapping, and the existence of ordered trajectories have substantial prior work. [Valentini and Westman](https://arxiv.org/abs/quant-ph/0403034), [Abraham, Colin and Valentini](https://arxiv.org/abs/1310.1899), [Contopoulos, Delis and Efthymiopoulos](https://arxiv.org/abs/1203.5598). Inverse construction with a phase and a transported density is related to [Patra and Jarzynski's flow-field methods](https://arxiv.org/abs/1707.01490).

Cesa, Martin and Struyve exhibited numerically chaotic trajectories with stationary nodes. Their examples establish that node motion is unnecessary for chaos. The driven construction above has a strictly positive wave amplitude and proves measure-theoretic mixing of the period map. [Cesa, Martin and Struyve (2016)](https://arxiv.org/abs/1603.01387)

We use Fayad's mixing theorem and, for the flat driven case, the 2026 gradient-steering theorem as external inputs. Our results are their Schrödinger realization, the all-intermediate-times coarse-entropy conclusion, and the static residue/flux estimates for the displayed family. They settle specific subquestions. A classification for generic undriven flat Hamiltonians and relaxation rates for a prescribed typical ensemble of eigenmodes remain open.
