# Fixed separation ratios for an inverse-wavenumber spectrum

[PC-2428](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2428) · Partial result. [Proof, counterexamples and scope](spectrum.md).

For the full one-dimensional spectrum of streamwise velocity in the **streamwise** direction, consider differences of the half structure function between $r$ and $b r$. Use the whole curve in $r$ at each chosen ratio $b$. Under a uniform log-Hölder assumption we prove that the desired growing plateau exists exactly when two such curves with incommensurate log steps converge uniformly to their corresponding logarithmic increments on a growing interval. There is a second version using monotonicity of the ordinary spectrum above an outer wavenumber. A single ratio can miss a log-periodic perturbation. This can happen with the same variance, incompressibility and no slip.

At Hölder exponent one the powers of the deterministic observation error are $2/5$ for ratios $2,2^{(1+\sqrt5)/2}$ and $1/2$ for a four-ratio scheme, with matching counterexamples. The estimates are local in log separation and include a window term. A whole structure function with the same uniform noise cannot beat the second power on this class.

No claim is made that a particular pipe, channel or boundary layer attains the limiting law. The test needs data or dynamical estimates on expanding intervals, and the regularity hypotheses require independent justification. The kinematic examples do not solve the forced wall-flow equations.

## Checks

Run the following in this folder with a current Python 3, standard library only.

~~~sh
python3 -IB check.py
python3 -IB replay.py
~~~

[Tests](check.py) and [recorded output](checks.txt) include the Fibonacci resonances, block sums, and direct cosine-integral quadrature on finite spectra at two resolutions. The last test integrates each component of the complex perturbation independently. At the first resonant frequency the measured amplitudes are below $10^{-7}$ for the dyadic test and about $0.776$ for the second test per unit spectral amplitude. These are numerical comparisons, with no floating-point step in the argument.

Run `lake env lean Ratios.lean` in a Lean project with Mathlib. The [Lean file](Ratios.lean) checks five auxiliary algebraic statements, including the golden-ratio separation estimate given the integer norm bound. See [compiler report](lean-report.json), [development log](log.md) and [technical record](actions.jsonl). The continuum proof is written mathematics. Replay checks the selected file history and does not execute recorded command strings.

## Sources and distinction

* [Davidson, Nickels and Krogstad](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/logarithmic-structure-function-law-in-walllayer-turbulence/B7FFBAF57B6A2F72C6B6F8E9A3129A4B) discuss the logarithmic structure function relation. [Wall-flow moment profiles](https://arxiv.org/abs/2406.18711), [near-wall variance](https://doi.org/10.1017/jfm.2024.467) and [Pirozzoli and Hwang](https://doi.org/10.1017/jfm.2026.11812) give physical context. The latter's primary pipe spectra use azimuthal wavenumber. One must distinguish the velocity component from the wavenumber direction.
* [Vigneron](https://arxiv.org/abs/1909.06078) studies approximate power laws and stability of the Wiener–Khinchin transform. [Bishop et al.](https://arxiv.org/abs/2602.02865) address spectral estimation from structure functions. Here the endpoint statistic is a difference of the raw cosine structure function at fixed ratios. The inverse estimates allow deterministic sup errors and unknown offsets.
* Small divisors in deconvolution have a substantial history. Compare [Johnstone and Raimondo](https://doi.org/10.1214/009053604000000391) and [Pensky and Sapatinas](https://arxiv.org/abs/1102.2298). We use a local periodization of a measured curve and a Mellin estimate to treat the finite separation window, with positive finite-variance lower examples.
