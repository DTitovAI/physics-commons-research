# A stealthy random disk stack with exponential low-frequency TE transmission loss

Denis Titov · Independent researcher

## 1. Interpretation and result

I address [PC-1333](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1333) as a question about the sufficiency of statistical isotropy and a gap in two-point diffraction. I use an isotropic law obtained by randomizing the frame of a stack with independent row displacements. Individual samples have a periodic direction, the law has an invariant frame variable under translations, and its random degrees of freedom per unit area tend to zero. Thus the conclusion is restricted if “disordered” requires fully two-dimensional disorder, a translation-ergodic isotropic law or a particular collective-coordinate ensemble.

Consider a host of unit relative permittivity and permeability. Use row coordinates $(x,y)$. In every row place radius-$r$ disks with centres
$$
 (a(j+\omega_n/2),h(n+1/2)),\qquad n,j\in\mathbb Z .
$$
Take $a=h=1$, $0<r<1/4$, and iid fair bits $\omega_n$. We give formulas with $a,h$ displayed. They work uniformly also for $a$ in a sufficiently small closed interval about one and $h=1/a$, keeping $r$ fixed. Translate the whole pattern uniformly within one cell and rotate its frame uniformly in the plane, independently. The area fraction is $f=\pi r^2/(ah)$. Set inverse relative permittivity to $1+d\chi$ with $\chi$ the disk indicator and $d<0$ small in absolute value. All coefficients are real, with a fixed higher disk permittivity. Use TE in the convention of electric field in the plane, magnetic field perpendicular to it.

**Theorem.** This stationary, statistically isotropic nonperiodic random pattern has an exact gap at $0<|q|\le K$ for any fixed $K<\min(2\pi/a,2\pi/h)$. There is $d_*>0$ such that for each fixed $-d_*<d<0$ there is $k_*(d)>0$ with the following property. Take any fixed host wavenumber $0<k<k_*(d)$, and any incidence across the rows with tangential wavenumber $p=ks$, $-1<s<1$. For a slab of $N$ consecutive rows with faces in the host gaps, let $\mathcal T_N$ be the exact power transmission, with homogeneous leads. Then
$$
 -\frac{\log\mathcal T_N}{Nh}\ \longrightarrow\ \frac{2\lambda(k,s,d)}h>0
 \quad\text{almost surely},\qquad
 \mathbb E_\omega\mathcal T_N \le C(k,d,s)e^{-c(k,d) N}.          \tag{1}
$$
Here $\lambda$ is the top exponent per row of a two-dimensional cocycle, and the mean estimate has a prefactor integrable in the incidence angle. Constants can be chosen uniformly over the indicated compact aspect interval for fixed $k,d$ (allowing $\lambda$ to depend on the aspect). This is a statement at every fixed parameter, with its own probability-one event. There is no assertion of a lower bound on the exponent uniform as $k$ descends to zero.

The slab is laterally infinite or, equivalently, uses exact phase-matched boundaries across any integral number of lateral periods. Its width in that formulation may grow with $N$. Faces are parallel to the rows in each drawn frame. A prescribed incident direction in laboratory coordinates yields a random $s$, choosing the incident side accordingly. Row reversal has the same law. The case exactly parallel to the rows has zero angular measure. The result concerns both typical and mean power crossing the stack. Flux conservation means that loss of transmission is reflection. It does not imply absorption, a formula for a bulk dielectric tensor, or point-spectrum localization in both dimensions.

## 2. Diffraction and physical scope

Stationarity follows from the uniform translation modulo the cell and shift invariance of the bits. Reflections also preserve the law. With probability one no translation with nonzero vertical displacement is a period. Such a displacement would shift the rows by a nonzero integer and force the binary sequence to agree with itself or its complement after that shift. Horizontal periodicity is retained.

In the frame of the sample, Fourier expansion of each row restricts the first wave-vector coordinate to $2\pi m/a$. At $m=0$ the remaining distribution is a deterministic vertical comb supported on $2\pi\mathbb Z/h$. Thus every test supported inside the punctured gap gives zero, configuration by configuration in the distributional sense. Equivalently, convolution against the inverse transform of such a test is zero, implying vanishing spectral measure there. A disk form factor preserves the gap. The mean number per area is $1/(ah)$ and no choice of contrast or size with $N$ is involved. At $a=h=1$ one can, for example, fix $K=\pi$ and $r=1/8$.

Even the nonforward **ensemble** diffraction can be made absolutely continuous if desired. Draw $a$ once with a bounded density in a small interval about one and set $h=1/a$. Keep $K=\pi$ and $r=1/8$. For even $m$ the horizontal Fourier coefficients are deterministic, giving reciprocal points with squared radii $(2\pi)^2(m^2/a^2+\ell^2 a^2)$. For odd $m$ the coefficients contain iid fair signs. Their autocorrelations at nonzero row separations vanish by independence and at zero separation are one, giving line measures continuous in the vertical frequency. Cross terms between different horizontal indices vanish under uniform horizontal translation. The nonzero reciprocal radii are nonconstant piecewise monotone smooth functions of $a$ with at most finitely many critical points on the interval. Averaging the radii and the angle gives absolutely continuous measures. Rotating the lines also gives absolute continuity by the same one-dimensional change of variable in the vertical frequency followed by angular averaging. Only finitely many indices enter a compact frequency region before integration. This option changes neither the density nor the common guaranteed gap. It still has a global frame variable.

## 3. Proof structure

1. [Exact reduction](transfer.md). For the infinite or truncated stack solve the infinitely many evanescent orders by an exponentially weighted contraction on both sides of a section. The remaining real two-dimensional dynamics retains the influence of distant rows. Truncation to vacuum leads preserves the logarithmic growth rate.
2. [Defect calculation](defect.md). A constant stack is elliptic for small positive $k$, even up to grazing. A loop comparing it to a single shifted row fails to commute with it. The leading noncommuting term uses a closed diffraction order going between **different** rows. An explicit strictly positive coefficient controls a remainder uniform in sample length.
3. [Random products](products.md). The invariance principle and the loop exclude zero Lyapunov exponent. A second argument using a causal change of coordinates bounds the mean transmission. This closes (1) at fixed contrast before any length limit.

The structure uses the stacked-slider idea of [Zhang, Stillinger and Torquato](https://arxiv.org/abs/1508.04728). The proof uses the exact scalar Maxwell equation and requires no convergence of a bulk effective-medium expansion. For the literature comparison and limitations see [log.md](log.md).
