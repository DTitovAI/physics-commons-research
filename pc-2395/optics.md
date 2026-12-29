# What the polarized four-wave mixing curves can test

Hazu et al. [H] infer a 9 parent for A. They locate the weak axial signal in the B region and report disappearance of the crossed-pulse signal at the energy monitored mainly for A. The two observations deserve different tests. I use the published figure coordinates and no raw detector data. [figures.py](figures.py) reads a separately obtained copy of [H]. See [sources](sources.md) and [checks](checks.txt).

## 1. Spectral window and poles

Figure 3(b) is plotted for 0.01 ps, inside pulse overlap on the reported 80 fs scale. Calibrate the horizontal axis from the 3360 and 3420 meV tick centres. The two interior labelled ticks agree within 0.04 meV with this interpolation. The centres of the vertical bracket strokes give intervals of approximately 3377.8–3380.3 and 3381.9–3397.1 meV. On the weak axial curve, displayed with a factor of 200, the highest dot centre lies near 3391.8 meV. Dot centres above half the plotted height span roughly 3383.4–3396.7 meV. These numbers depend slightly on the baseline. The strong part of the axial band does indeed fall in the second window. Dots in the first window lie on a rising wing, which does not identify a separate line.

A window built from transverse and longitudinal features of an in-plane response is not the energy of a symmetry-resolved axial pole. An intensity maximum in a broadband nonlinear experiment can also depend on input spectra, propagation and other time orderings. In particular, one cannot convert the second window into a 9 exclusion by a product rule for a single resonant photon without validating that identification. The plots in [H] and the Tokyo Denpa measurements in [W] are from different samples. I do not subtract energies across them.

Here is an exact ambiguity at the level of the detected field. Use the Fourier convention with $e^{i\omega t}$ in the forward transform. Given any causal axial output kernel, apply the transfer function
$$A_{\Omega,\gamma}(\omega)=
 \frac{\omega-\Omega-i\gamma}{\omega-\Omega+i\gamma}
 \frac{\omega+\Omega-i\gamma}{\omega+\Omega+i\gamma},\qquad \gamma>0.$$
Its poles lie in the lower half-plane. Its impulse response is a prompt term and decaying causal terms, and the paired factors give the reality symmetry. For real frequency it has unit modulus. In a cubic kernel it acts on the total output frequency, preserving input permutation symmetry and axial symmetry. All frequency-resolved powers of that component are unchanged, including their dependence on externally scanned pulse delay. The same holds for an incoherent sum with the perpendicular component. A generic input spectrum without a zero at the added pole retains it in the complex output. The pole position can thus vary without an intensity signature in this class of kernels.

This argument applies before any measurement mixing components coherently or gating the emission time. It illustrates a phase ambiguity. It gives no license to insert a new *linear* exciton into a specified microscopic Hamiltonian, and does not identify the origin of the B-region peak. Phase-resolved nonlinear data with a calibrated propagation transfer function would directly test this freedom.

## 2. An angular consistency check without a microscopic band model

Fix pulse 1. Write the incident field of pulse 2 as $X\cos\phi+Z\sin\phi$, where the vectors can include fixed spectral shapes, optical mixing and propagation. Assume perturbative third-order self-diffraction in $2k_2-k_1$, common gain and a fixed square-law detection scheme. The field for that channel is quadratic in the two coefficients of pulse 2. Its intensity is a real homogeneous quartic on the unit circle, even if the detection integrates many frequencies and field components. At any delay it lies in the span of

$$1,\ \cos(2\phi),\ \sin(2\phi),\ \cos(4\phi),\ \sin(4\phi).$$

The same holds for the difference of two fixed delay-window averages. This subtraction removes an arbitrary constant vertical offset for each trace. For the seven angles $j\pi/12$, $0\le j\le6$, put $c=1+\sqrt3$ and
$$w=\frac{(1,-c,c,0,-c,c,-1)}{2+4c}.$$
Then $w^T I=0$. Indeed the coefficient polynomial before normalization factors as
$$(1-z^2)(1-\sqrt3 z+z^2)(1-z+z^2).$$
Its roots include $1,e^{\pm i\pi/6},e^{\pm i\pi/3}$. No crystal mirror symmetry or phase choice is required. For an observed contrast vector $Y$, any set of additive corrections making it consistent must have maximum absolute value at least $|w^TY|$ since $\|w\|_1=1$. For per-trace multiplicative corrections $Y_j\mapsto (1+\delta_j)Y_j$ the analogous lower bound on $\max|\delta_j|$ is $|w^T Y|/\sum |w_jY_j|$ whenever the denominator is positive. These are necessary bounds.

**Test on Figure 4(a).** Take the horizontal frame as $[-4,4]$ ps. In each window sample 1024 equally spaced subinterval midpoints. Use the middle of the topmost and bottommost intersections with the corresponding printed stroke at each abscissa. Form a contrast to the mean over $[-3.92,-3.30]$ ps, taking height positive upward. This reference only fixes a linear contrast. No assumption of a vanishing negative-delay response is needed. The central window $[-0.12,0.12]$ ps gives, in PDF points up to rounding,

$$(81.440,\ 58.013,\ 47.933,\ 32.273,\ 10.962,\ 1.821,\ 0.112).$$

The residual is 2.229 points, about 2.74% of the first contrast. The multiplicative lower bound for these midlines is 7.09%. To allow for the stroke widths, let $h_j$ be half the sum of the mean vertical spans of the stroke in the two windows. Any selection inside every sampled vertical span changes the residual by at most $\sum|w_j|h_j$. This gives the following diagnostics.

| Window (ps) | Absolute residual (pt) | Stroke allowance (pt) | Excess (pt) |
|---|---:|---:|---:|
| $[-0.12,0.12]$ | 2.229 | 1.554 | 0.675 |
| $[-0.90,-0.52]$ | 1.232 | 0.599 | 0.633 |

Using 256 midpoints changes the central midline residual by less than 0.0001 point. These are numerical measurements on the PDF at the stated sample positions. They are conditional on the indicated angle and delay scales. The calibration check fails even allowing for vertical stroke position. Rescaling between curves, delay registration, fluctuations, background, plotting simplification, higher orders or angle-dependent pulse changes could all matter. This is not a significance test on the apparatus or evidence against either band order. The plotted 90-degree trace alone cannot calibrate a quantitative exclusion for a weak transition.

## 3. Why extinction needs a lower bound

For example in the ideal mirror geometry with $x$ perpendicular to the axis and $z$ parallel to it, the allowed components can take the form
$$P_x=a\cos^2\phi+b\sin^2\phi,\qquad P_z=c'\cos\phi\sin\phi.$$
Here $a,b,c'$ may be complex functions of frequency and delay for fixed first polarization $x$. The crossed endpoint tests $b$, a mixed nonlinear coefficient. A linear axial transition allows response channels but does not set a positive lower bound for $|b|$. For a concrete limit take separable in-plane and axial optical sectors with a sum of independent polarization functionals. Each sector may have nonlinearities and the axial one can have a nonzero linear dipole. All mixed derivatives vanish. Adding a small mixed term changes the endpoint continuously. Whether such suppression occurs in the actual exciton and biexciton system requires a dynamical calculation or a calibrated reference. An allowed channel alone cannot exclude it.

A scale check also cautions against using the LT separation directly as an oscillator strength. In a lossless **two-pole** model with transverse poles $t,u$ and longitudinal zeros $l,v$, normalize the high-frequency background to one. The dielectric ratio is
$$\frac{(l^2-E^2)(v^2-E^2)}{(t^2-E^2)(u^2-E^2)}.$$
Its lower-pole coefficient in the convention $2tF_t/(t^2-E^2)$ is
$$F_t=\frac{(l^2-t^2)(v^2-t^2)}{2t(u^2-t^2)}.$$
The nominal [W] numbers used in [the finite examples](proof.md), with the upper in-plane transverse energy reset to 3381.50, give 5.263 and 0.236 meV for the in-plane and axial reduced coefficients. Their ratio $R$ is 0.04476, compared with $0.19/1.97\simeq0.0964$ for the LT separations. If these reduced strengths represented the dipole-squared ratio and all other factors were equal, replacing two of four dipoles in a cubic amplitude would scale intensity by $R^2\simeq0.0020$ and replacing four by $R^4\simeq4.0\times10^{-6}$. This illustrates sensitivity only. Background dielectric factors, actual joint states, linewidths, tensor weights and geometry are essential. Neither number predicts the measured intensity or supplies its detection limit.

The independent tests to request are a common-scale delay scan with measured incident Jones vectors and powers, a calibrated upper limit at the crossed endpoint, and a complex spectrum or resolved identification of the axial pole. Match those to the symmetry test in [the main result](proof.md) on the **same** specimen. No microscopic fit of the red band, inference of an experimental noise floor, or claim to settle the dispute is made here.
