# How small can a seed for irreversible mixing be?

**PC-90030** · Denis Titov · Independent researcher · Partial result for [Shuai Meng's stratified channel](https://github.com/OpenRSI-Foundation/physics-commons/issues/406).

1. [A nonlinear exclusion](exclusion.md). For the prescribed 10% sorted-mixing target, the continuum threshold is at least $2.5\times10^{-12}$. This allows arbitrary modes generated during evolution and even enlarges the initial velocity class. A fixed positive energy metric covers the entire diffusing base state with a time-dependent growth estimate.
2. [A singular response law](sorting.md). At energy $\epsilon^2$ a nonzero first-order horizontal wall variation incurs a negative term of order $\epsilon^2\log(1/\epsilon)$ in the gain over diffusion. We compute the finite term too. Optimizing the leading slope reduces to a quadratic form on the common kernel of the two wall observations, followed by an inverse-logarithmic correction.

The gap to the [numerical candidate from 21iridescent](https://github.com/OpenRSI-Foundation/physics-commons/issues/809) remains large. The exact threshold, a better feasible disturbance and a verified winning frequency are outside these claims.

## How to reproduce

The [catalog](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90030) specifies expert review. The proposal's nonlinear simulation protocol tests candidate upper bounds. No new candidate is submitted. The exclusion uses the proof plus the ball-arithmetic checks. Run with assertions enabled, from this directory. The tested environment used Python 3.12, NumPy 2.3.5, SciPy 1.18.1 and python-flint 0.8.0.

~~~sh
python3 -B certify.py
python3 -B audit.py
python3 -B diagnostic.py 16 1600
python3 -B diagnostic.py 26 4000
python3 -B diagnostic.py 34 8000
~~~

- The first command must finish with ALL CHECKS PASSED. It constructs and verifies all 2,300 finite positivity tests and the supporting bounds. The other commands are optional numerical diagnostics. No network access, external solver, candidate files or additional inputs are needed after the packages are installed.
- [metric.py](metric.py) proposes floating-point arrays using a trial Lyapunov equation. Different linear algebra libraries can yield slightly different proposals. [certify.py](certify.py) checks the proposal it actually received as a point matrix using complex balls. A working proposal on any one installation suffices for this existence proof. [thermal.py](thermal.py) constructs profile enclosures and handles polynomial transforms. [certificate.txt](certificate.txt) gives the complete successful output of the final sweep.
- [audit.py](audit.py) checks low weak matrices separately using Gaussian images, direct quadrature and integrated polynomials. It also tests the finite part of the sorting expansion on an explicitly integrable one-wall example. [diagnostic.py](diagnostic.py) explores the small-energy optimizer. [diagnostic.txt](diagnostic.txt) records the three refinements.
- [Work log](log.md) and [technical records](trace.jsonl).

## Comparison

[Marcotte and Caulfield](https://arxiv.org/pdf/1709.08454) discuss fixed-energy optimization and comparison with diffusion in a stratified channel. [Iligaray, Aballay and Fuentes](https://arxiv.org/pdf/2604.23915) use Lyapunov functions and tail control in the unstratified Poiseuille problem. The present finite-time calculation tracks the evolving stratification and the scalar, with clamped stream polynomials, an infinite tail in derivative coordinates and a separate estimate on the nonlinear term. The approach to retaining a signed response is related to [our earlier different problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/810). Here the wall degeneracy prevents use of a regular quadratic formula in general.

The [pinned numerical study](https://github.com/21iridescent/pc-90030-stratmix-mine/blob/d61deb96392608d2b0c64eb4f327f2cf5f2b2761/README.md) reports a feasible candidate at approximately 0.00324. We have not independently rerun its DNS. Neither its numerical value nor the calibrated cutoff is an input to the lower bound.
