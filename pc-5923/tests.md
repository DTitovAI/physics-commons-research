# Tests of the slab calculation

These are internal checks. The proof handles a continuum ensemble. The simulation has sampling and time discretization error. We have no experimental measurements.

## 1. Quantitative predictions made before comparison

In the parameters of §7 of [the proof](proof.md), take $A=1$. Work per period must lie within 0.0074 of 0.25. The cycle mean kinetic excess is between 0.230 and 0.258. At $\xi=1.5$, (10) gives a pre-pulse cosine near 0.5194 with error below 0.071 for $0\le\nu\le0.005$. The bath gives about 0.6670. Here the bounds on power use rational arithmetic. The Fourier numbers are numerical evaluations of the explicit formula. Test the work into speeds above 2 independently by comparing to the mean excess of $(|v|^2/2-2)_+$ over the bath. At stationarity they agree by (17), since $r=1$.

[check.py](check.py) and [output](check_output.txt) compute the geometric moments in (4), the contraction and power inequalities, and the characteristic function. With $Y$ the Maxwell speed, $\mathbb E Y\le\sqrt3\sigma$. The script uses $1.05$ in its place. For the sawtooth force the sine coefficient of the odd kernel with the complex Fourier convention is $-i/(2\pi m)$. The last test compares its imaginary part with a grid sum, using modes 1, 3, 8. Replacing $m$ by 1 would go undetected at the first mode.

## 2. Nonlinear particle check

[plasma.cpp](plasma.cpp) evolves the charge distribution with a common field per realization. We use two grid resolutions, 4096 and 8192 particles, each value of $\beta$ and both $\nu=0,0.005$. The initial sampling is from the uniform thermal bath. Each run discards 20 periods and records 160 more. With a gyrotropic bath the transverse squared speed suffices. A deflection at fixed speed gives a uniform parallel direction cosine. This is the exact angular marginal for this calculation.

Clouds deposit linearly onto a periodic grid. A centered cumulative sum of density minus background gives the field at grid sites. Remove the field mean and interpolate linearly. The pulse substeps use exact integrals of $g$ on four subintervals, with the sinusoid evaluated at the particle midpoint position. Subsequent drift has 6 or 12 steps. The split advection and jump update treats a replacement by an independent spatial and thermal draw and uses the exact probability of at least one jump of each type over its half step. The scattering time within a half step is approximated. Replacements and scatterings in a force-free step preserve the stated thermal law. The trajectory work for an electric increment uses its product with the average of the incoming and outgoing parallel velocities. This gives exact kinetic accounting for that substep.

From the [eight runs](plasma_output.txt), outward rounded:

- pre-pulse cosine from 0.518 to 0.522,
- external work from 0.247 to 0.253,
- mean kinetic excess from 0.246 to 0.253,
- excess energy observable above speed 2 and the corresponding force work both from 0.056 to 0.061, with paired absolute discrepancies below 0.001.

The bath value subtracted for the last comparison is
$$
 \frac{\sigma^2}{2}\left[(3-y^2)\operatorname{erfc}(y/\sqrt2)
       +3\sqrt{2/\pi}\, y e^{-y^2/2}\right],\qquad y=2/\sigma ,
$$
from one radial integration by parts. These are bulk checks. The small electric field energy is sensitive to grid and particle noise. The raw field energies in the column labeled W_field range from 0.00015 to 0.00034, strongly dependent on the number of particles. Their direct combination with self_work fails to resolve the continuum field balance. Neither the screening coefficient nor the asymptotic tails can be inferred from these raw moments.

A separate paired diagnostic estimates the smaller signal. Launch a second ensemble with identical initial particles, times, injections and scattering cosines. Give these copies no electric field. Their exact spatial distribution stays uniform with zero conditional current under the prescribed drive, even for the discrete streaming and jump law. The corresponding continuum field and current both vanish. At each grid time subtract the thermal ensemble's grid field from the original field to obtain $E_c$. Use this only for measurement. No particle dynamics is changed. Compute
$$
 W_{\rm paired}=\frac{\langle E_c^2\rangle}{2\kappa},\qquad
 P_{\rm paired}=\frac{1}{N}\sum_i[u_i E_c(x_i)-u_i^0 E_c(x_i^0)]
$$
and time average, using the same midpoint convention for the driven velocity. The superscript zero denotes a thermal copy. The columns W_paired and work_paired give these readings. This subtraction is performed before the products. It reduces fluctuations in charge and current, with possible residual finite-sample bias in their products. The paired energies lie between $5.0$ and $5.4$ times $10^{-6}$, and $|1+P_{\rm paired}/(2W_{\rm paired})|<0.04$ for all eight runs. The factor 2 comes from the second identity of (15) at $r=1$. The work uses sampled currents and is not set by the energy identity. The discrepancy checks consistency at the given resolutions. It is not an error bound or a confidence interval.

## 3. Induced field without particle noise

Linearize (2) from $M$ at $\nu=0$ for one unit area pulse of infinitesimal amplitude on harmonic $m=8$. Take a complex unit Fourier input and evaluate the derivative at zero amplitude. With $k=2\pi m/L$, $a(t)=g(t/d)/d$, $d=0.0008$ and $r=1$, integrating the freely streaming Maxwellian derivative and using $ik E=\kappa n_k$ with $\kappa=\lambda/L=0.05/640$ gives
$$
 E(t)=-\kappa\int_0^t(t-s)e^{-(t-s)-\sigma^2 k^2(t-s)^2/2}
                [a(s)+E(s)]\,ds .
$$
Independently evolve probabilists' Hermite moments $z_j$ normalized by $\sqrt{j!}$ in $u/\sigma$. They start at zero and satisfy
$$
 \dot z_j=-z_j-ik\sigma(\sqrt j\, z_{j-1}+\sqrt{j+1}\,z_{j+1})
      +\mathbf 1_{j=1}(a+E)/\sigma,\qquad E=\kappa z_0/(ik).
$$
[stress.py](stress.py) compares composite trapezoid Volterra integration with fourth order Runge–Kutta on 16 moments. Grids have a breakpoint at $d$. The [results](stress_output.txt) at time 1 converge near $-2.87083\cdot 10^{-5}$. The final difference is below $1.1\cdot10^{-10}$. Omitting the mode index in the field solve gives about $-2.29646\cdot10^{-4}$. These two time evolutions share the local coupling. To check that coupling separately, take a density $1+\rho\cos(k_m x)$ with $\rho=1/2$ and integrate the cell masses by the same centered primitive as in the particle method. The continuum field amplitude must be $e_m=\kappa\rho/k_m$, and the energy must be $e_m^2/(4\kappa)$. On a 4096 point grid the ratios to these two predictions differ from one by less than $2\cdot10^{-5}$ and $4\cdot10^{-5}$ respectively for $m=1,3,8$. Both checks would fail if the local coupling were confused with the integrated coupling.

## 4. Rare events

In the straight-flight limit an axial particle at speed $R$ samples a signed kick with amplitude $|G(kRd)|$ for $A=1$. Given this amplitude $a$, a uniform phase gives probability $\arccos(0.8/a)/\pi$ of exceeding 0.8 if $a>0.8$, zero otherwise. In [stress.py](stress.py), integrate this over duration at mode 8. The variation bound $|G(y)|\le 3/|y|$ allows truncation. Once $kRh>3/0.8$ the change of variables $z=kRd$ gives exact scaling $R^{-\beta}$ in this diagnostic. Check the absolute transform separately against direct quadrature of the pulse. This detects an incorrect multiplicative constant even when a ratio test passes.

[tail.py](tail.py) and [results](tail_output.txt) directly integrate the peak of the phase-duration exponential moment after scaling both coordinates by $\sqrt\zeta$. For numerical stability the phase deficit uses $1-\cos\phi=2\sin^2(\phi/2)$. The test integrates a finite rectangle in the scaled coordinates and compares to the infinite-domain analytic coefficient, including the phase Gaussian and duration gamma integral. At tilt 10000 the ratios differ from 1 by less than 0.002 for both $\beta$ values. The script also checks both sides of the drift threshold against finite angular weights and checks that dropping the ordinary-period term changes that threshold.

This tests ingredients in (13). Formula (1) is established by the two inequalities in §§4–5. The constants $H_*-\beta$ can be very negative in this example. Extrapolating (1) to laboratory or simulated bulk speeds would be unjustified.
