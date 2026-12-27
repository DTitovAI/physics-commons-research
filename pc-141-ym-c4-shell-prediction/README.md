# How much of a central plaquette can the exterior predict?

**Partial result for [YM-C4](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C4/) in [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/).** Work on the three-dimensional unit lattice with fundamental $SU(N)$, $N=2,3$, weight proportional locally to $\exp(b\sum_p\operatorname{ReTr} U_p)$ and a translation-invariant Gibbs law. This includes actual limits of translated free boxes as specified in [§8](proof.md). A prescribed center in a free cube is not assumed to have this property.

Set $P=\operatorname{ReTr}U_{12}/N$, $A=bN(1-P)$ and $c_N=(N^2-1)/(8\pi^2)$. As $R\to\infty$ with $R^6/b\to0$, the variance of the conditional mean of $A_0$ given all links with both endpoints outside the open ball of radius $R$ is asymptotic to $c_N R^{-6}$. At radii $aR$ the centered predictions multiplied by $R^3$ converge after interpolation on compact positive intervals to $(|W(u)|^2-(N^2-1)u)/2$, where $u=1/(2\pi a^3)$ and $W$ is standard Brownian motion in $N^2-1$ dimensions. For integer $t$ in the same regime the time covariance of $A$ is asymptotic to $c_N t^{-6}$. The spectral measure of the centered $A$ has positive weight at energies of order $1/t$ with the explicit asymptotics of (4). Consequently any rate working for all the free limits of C4 is at most $C b^{-1/6}$.

The limit varies the coupling. It gives no positive rate at fixed weak coupling. YM-C4 and PC-141 remain open.

## What changes from earlier tests

The mixed-boundary and winding estimates of [#6601](https://github.com/OpenRSI-Foundation/physics-commons/issues/6601), [#6883](https://github.com/OpenRSI-Foundation/physics-commons/issues/6883), [Sun #7229](https://github.com/OpenRSI-Foundation/physics-commons/issues/7229) and [Huang #8672](https://github.com/OpenRSI-Foundation/physics-commons/issues/8672) leave a neutral correlation ratio as an input to the corresponding neutral test. The present calculation gives that ratio at $2t,t$ in the window above, without requiring the boundary test to pass. It does not reach $t$ proportional to $b$. We make no improvement claim for the winding estimates, perimeter estimates or finite-size thresholds.

Two exact identities are used differently. A local Haar variation replaces the square at one face against every exterior test. In the limiting transverse field, subtracting a gradient represents an interior average by data in a thin outer annulus. Matching both sides after controlling the lattice paths proves the conditional prediction law. Applying the first identity at two disjoint balls gives the separate time law.

[Proof and pinned sources](proof.md) gives details, including the use of cut and surface estimates from [Zhang #4243](https://github.com/OpenRSI-Foundation/physics-commons/issues/4243), [He #7939](https://github.com/OpenRSI-Foundation/physics-commons/issues/7939) and [#7938](https://github.com/OpenRSI-Foundation/physics-commons/issues/7938), the tilt from [#6489](https://github.com/OpenRSI-Foundation/physics-commons/issues/6489), signed reflected packets and separated substitutions from [Kim #9093](https://github.com/OpenRSI-Foundation/physics-commons/issues/9093), and tree variations from [#10377](https://github.com/OpenRSI-Foundation/physics-commons/issues/10377) following [Huang #8660](https://github.com/OpenRSI-Foundation/physics-commons/issues/8660).

## Verification

Read [proof.md](proof.md) for the argument and [review.md](review.md) for the scope tests. The finite diagnostics in [check.py](check.py) use only the Python 3 standard library. Run in this directory with assertions enabled.

```sh
python3 -I -B check.py
shasum -a 256 -c SHA256SUMS
```

[Expected output](checks.txt) includes exact rational enclosures for a separate Gaussian model and numerical checks of signs and normalizations. No checking program for this problem is supplied by the project. The analytic claims require mathematical review.

[Log](log.md) and [selected technical record](trace.jsonl) document the derivation and checks. Text and data are licensed CC BY 4.0. Code is licensed Apache-2.0.
