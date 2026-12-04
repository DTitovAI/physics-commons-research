# How many wave numbers distinguish a two-fluid plasmon from a phonon–carrier doublet?

For two longitudinal coordinates with stiffness affine in $k^2$, three distinct nonzero wave numbers determine whether the stiffness at zero wave number is singular. Two wave numbers can give identical **entire complex spectra** for two mobile fluids and for one carrier coupled to a dispersive optical phonon. The proof constructs such a pair for any two sampling points. It gives a three-point error bound and a specific test using three standing modes in an ideal confined slab. No experimental resonance is assigned here. [Physics Commons PC-428](https://openrsi.foundation/openrsi-physics/#commons/p/PC-428)

## Model and observable

Fix one propagation direction, sample and carrier population. In mass-normalized coordinates use the two-mode characteristic polynomial

$$
P_x(s)=\det\!\left(s^2 I+s\Gamma(x)+B+xU\right),\qquad x=k^2 .
$$

Here $s$ is a complex time exponent, $B,U$ are constant real symmetric matrices, and the damping $\Gamma(x)$ is independent of frequency at fixed $x$. It can mix the two coordinates and can vary with $x$. The physical examples use passive damping. We assume the material model holds for the sampled modes and that the response resolves all four roots with multiplicities. Two observed real resonance frequencies alone do not determine the product in a damped system. For two underdamped conjugate pairs $-\eta_\alpha\pm i\omega_\alpha$ the required product is $p(x)=\prod_{\alpha=1}^2(\eta_\alpha^2+\omega_\alpha^2)$. Dark modes, peak frequencies in a broad asymmetric line and its linewidth without a pole model need separate treatment.

The two mobile carrier fluids have $B=cc^\mathsf T$ and $U=\mathrm{diag}(u_1,u_2)>0$. The signs in $c$ may encode charge signs; its two squared entries $A_1,A_2$ are screened oscillator strengths. One way to obtain the stiffness is to mass-normalize the longitudinal polarizations, eliminate the electrostatic field by Gauss's law, and add the two positive pressure terms $u_i k^2$. Rank one of $B$ gives a neutral combination at $k=0$; its undamped squared frequency starts at order $k^2$. The comparison model replaces the second mobile fluid by a charged optical oscillator with gap $\Omega>0$, adding $\mathrm{diag}(0,\Omega^2)$ to $B$. Its stiffness has determinant $A_1\Omega^2>0$ if the first carrier is present. The oscillator may disperse, with slope $u_2$. These hypotheses specify two physical alternatives. Other gapless modes or extra resonances require their own model. [Two-fluid hydrodynamics](https://arxiv.org/abs/1712.08580) · [Longitudinal phonon–plasmon dispersion measured by Raman spectroscopy](https://doi.org/10.1016/0038-1098(79)91165-7)

## Three exact samples and their uncertainty

Since the quartic is monic, the product of its four roots is

$$
p(x)=P_x(0)=\det(B+xU)=a x^2+b x+c_0,\quad
(a,b,c_0)=(\det U,\operatorname{tr}(\operatorname{adj}B\,U),\det B).
$$

Damping cancels identically. In the additional special case of a strictly local optical phonon with $u_2=0$ and diagonal $U$, $p(x)/x=b+c_0/x$ decreases, whereas for two mobile fluids it increases as $a x+b$. Two exact products can distinguish that narrower pair of models. Phonon dispersion changes this argument because $a$ and $c_0$ can both be positive.

For arbitrary distinct $0<x_1<x_2<x_3$ let

$$
w_i=\frac{x_jx_\ell}{(x_i-x_j)(x_i-x_\ell)},\quad \{i,j,\ell\}=\{1,2,3\}.
$$

Lagrange interpolation at zero gives $c_0=\sum w_i p(x_i)$ with signs $+,-,+$. Given simultaneous product bounds $L_i\le p_i\le H_i$, the interval for $c_0$ runs from $w_1L_1+w_2H_2+w_3L_3$ to $w_1H_1+w_2L_2+w_3H_3$. These endpoints are sharp for an unrestricted quadratic and a rectangular uncertainty set: independent choices of the three endpoints realize them. Additional positivity constraints or correlated errors can reduce the interval. For underdamped poles, simultaneous rectangular bounds on the nonnegative $\eta_\alpha,|\omega_\alpha|$ propagate by squaring their respective endpoints and multiplying the two resulting positive intervals.

A strictly positive lower endpoint rules out two mobile fluids in the assumed model. An interval containing zero also admits sufficiently small departures at the level of this test. An entirely negative interval contradicts both physical stiffness models. With common product error $\epsilon$, the half-width is

$$
\epsilon\sum_i|w_i|=\epsilon\left[1+
\frac{2x_1x_3}{(x_2-x_1)(x_3-x_2)}\right].
$$

For fixed endpoints this is minimized at $x_2=(x_1+x_3)/2$, giving the factor $1+8x_1x_3/(x_3-x_1)^2$. Equal spacing refers to $k^2$. If the product merely satisfies $|p'''(x)|\le M$ all the way from $0$ to $x_3$, interpolation adds an extrapolation uncertainty at most $M x_1 x_2 x_3/6$, by the three-node remainder formula. The data at three momenta alone cannot bound $M$.

## Any two wave numbers can give exactly the same full spectrum

Fix $0<l<h$ and common damping $\Gamma=\gamma I$. The quartic then depends only on trace and determinant of $K=B+xU$, since $P=(s^2+\gamma s)^2+\mathrm{tr}(K)(s^2+\gamma s)+\det K$. In consistent dimensionless units take:

| Model | Slopes $(u_1,u_2)$ | Strengths $(A_1,A_2)$ | Bare optical gap squared |
|---|---|---|---|
| Two mobile carriers | $(1,4)$ | $(T/2,T/2)$ | $0$ |
| Carrier and dispersive phonon | $(2,3)$ | $(A,T-A-G)$ | $G$ |

Set $A=T/2-2(l+h)$, $G=2lh/A$ and choose $T$ large enough that both strengths are positive. Both traces are $T+5x$. The determinants are $4x^2+(5T/2)x$ and $6x^2+(2T+A)x+2lh$. Their difference is $2(x-l)(x-h)$. Thus all four complex poles coincide at both measured momenta for every common $\gamma$. For small positive $\gamma$ both pairs are underdamped. Both modes have nonzero overlap with the charge vector $c$ at these momenta: a dark eigenvector would be perpendicular to $c$ and an eigenvector of the diagonal bare stiffness, whose two diagonal entries are distinct for each $x>0$ in both examples. This counterexample applies even if a measurement provides the complete pole sets without error. Residues or independently known material parameters could add information.

For $l=1,h=2$ a smaller choice is $T=16$, giving $(A_1,A_2,G)=(2,12,2)$ in the phonon model. The products at $x=1,2,3$ are $(44,96,156)$ for two carriers and $(44,96,160)$ for the phonon model. The observable extrapolates to 0 and 4, respectively. Even simultaneous errors of $\pm1/4$ on each product leave the phonon intercept strictly positive, with lower bound $9/4$.

## A confined slab with mode-indexed data

The same test has an exact finite-geometry realization. Consider a homogeneous slab $0<z<L$ with purely normal longitudinal motion, zero exterior normal field for the free modes and vanishing normal mode coordinates at both faces. For mobile fluids these are hard-wall conditions on the normal polarizations at nonzero frequency. For the dispersive phonon comparison assume a pinned normal displacement at both faces. Gauss's law fixes $D_z$ to a spatial constant, zero for the free modes in this open-circuit idealization. Eliminating the field gives the local restoring term $cc^\mathsf T$. In the interior the stiffness operator is $B-U\partial_z^2$. Constant damping matrices, or damping diagonal in the spatial sine basis, leave each sine subspace invariant. Projection on $\sin(m\pi z/L)$ gives exactly $P_x$ at $x_m=(m\pi/L)^2$. Material parameters are held fixed across the three modes.

The odd indices $m=1,3,5$ all have nonzero spatial integral and give nodes proportional to $(1,9,25)$. In this geometry the observable is

$$
c_0=\tfrac{75}{64}p_1-\tfrac{25}{128}p_3+\tfrac{3}{128}p_5.
$$

Its worst-case equal-error factor is $89/64$. Branches must be separately assigned to the three standing-wave indices and their charge overlaps resolved. This calculation assumes specific boundaries for both coordinates. Inferring one bulk wave number from the radius of a sphere or from an unassigned extinction peak requires solving that geometry's boundary problem. The slab is a confined, model-specific identification test, not a report of an observed semiconductor acoustic plasmon. [Full-wave scattering in semiconductor nanostructures](https://arxiv.org/abs/2604.28083)

## Prior work and independent calculation

Maack et al. derived the two-fluid dispersion and calculated nanosphere spectra. Abstreiter et al. measured wave-vector-dependent plasmon–phonon modes, including damping and effects of the wave-vector distribution. Schubert derived determinant/product relations for polar vibrations. We use established mode determinants and interpolation. The specific results here are the arbitrary-two-sample isospectral construction within the two physical families and its matching three-sample test with uncertainty and standing-mode design. They do not demonstrate which model describes an actual spectrum. [Maack et al.](https://arxiv.org/abs/1712.08580) · [Abstreiter et al.](https://portal.fis.tum.de/en/publications/coupled-plasmon-lo-phonon-modes-and-lindhard-mermin-dielectric-fu/) · [Schubert](https://arxiv.org/abs/1602.08785)

Run the following in this folder. The script expands both quartics in rational arithmetic on 220 three-point grids, checks all eight corners of the error box and extracts the slab intercept independently by diagonalizing the damped four-dimensional time evolution. It requires Python 3 and NumPy. Physics Commons lists this problem for expert review. [Script](dispersion.py) · [Reference output](checks.json) · [Research log](log.md)

~~~sh
python3 dispersion.py
~~~
