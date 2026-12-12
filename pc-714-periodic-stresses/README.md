# Predicting periodic Reynolds stresses and the limit of fixed moment order

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Proposed partial result for [PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714) · AI-assisted with OpenAI Codex. Written proofs submitted for scrutiny. Theorems below refer to claims in the manuscripts. No independent verification of these manuscripts is asserted.

## What can be predicted?

1. **[A convergent calculation](enclosures.md).** For periodic incompressible viscous flow on a finite time interval, use initial joint Fourier moments of increasing order and initial mean energy. Optimize over finite sets of approximate path coordinates with explicit errors in the momentum and energy constraints. The resulting outer enclosures converge to both sharp endpoints over Leray–Hopf trajectory laws. The entire attainable set of Reynolds stress fields is recovered in the limit in spacetime $L^1$ Hausdorff distance. If the field is unique, a finite stopping test eventually certifies any prescribed positive accuracy. The bounded-energy result includes a known finite-mode force. The unforced extension beyond a common energy radius uses initial energy-tail information.
2. **[A short-time calculation with no fitted constants](example.md).** In a cyclic 3D flow from $(\sin z,\sin x,\sin y)$, the net nonlinear transfer out of the initial shell by time $1/4$ is between 3.0566% and 3.0576% of initial energy uniformly for $0<\nu\le10^{-6}$. The associated two-sign ensemble has a tested Reynolds stress strictly between 0.721502 and 0.721528. A degree-seven comparison polynomial and relative energy give an explicit certificate.
3. **[A proposed transfer of nonuniqueness](periodic.md).** Given the unstable whole-space similarity profile and spectral estimates of Hou, Wang and Yang, impose a spatial cutoff on the nonlinear tensor in the projected heat integral, compare periodic and whole-space kernels and solve a coupled fixed point problem with terminal unstable data. This would give unforced suitable Leray–Hopf branching from a dense set of singular finite-energy data on a cubic three-torus. The specific question of periodic localization appears in [HWY, Remark 3](https://arxiv.org/pdf/2509.25116v3#page=20). Review of this extension is particularly requested.
4. **[A uniform obstruction for smooth ensembles](statistics.md).** Using (3), an entire initial law can leave the future projected Reynolds force ambiguous for rough solutions. For smooth paths the result has different quantifiers. In any given open kinetic-norm ball there is a fixed test with a fixed positive future separation for pairs of ensembles matching every initial spatial moment through any prescribed finite order. The pair may depend on that order. Small signed interpolation corrections are converted into two positive probability laws.

Items 1 and 2 are independent of 3 and 4. Only the optional Gaussian margin in item 1 uses [our Problem 59 estimate](https://github.com/DTitovAI/physics-commons-research/blob/d91db3965c02fb72ce1bf5163be75488591e75cc/problem-59-gaussian-stress/proof.md). Item 4 depends on 3. Increasing the moment order for one fixed input law and requiring uniform success at a single finite order on an energy ball are different problems.

## Relation to the question and prior work

[Zambrano and Duraisamy](https://arxiv.org/abs/2511.00669) use phenomenological assumptions to close higher moments in a physical-space two-point model. [De Lellis and Székelyhidi](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/RSTA_CamilloLaszlo.pdf) survey weak stability and the closure question. Here the input law is progressively resolved, without a universal single-valued low-order constitutive law. The approach does not select one physically observed branch, prescribe an unknown stationary law, give a practical cost bound, or close the general infinite-volume problem of fully developed turbulence.

[Schöpke, issue 84](https://github.com/OpenRSI-Foundation/physics-commons/issues/84) gives a periodic layered instantaneous covariance obstruction. Our [earlier PC-714 result, issue 638](https://github.com/OpenRSI-Foundation/physics-commons/issues/638) matches entire two- and three-time histories using unbounded random shear amplitudes and studies a moment-growth threshold. The present smooth obstruction trades that history for a fixed energy bound and arbitrarily high prescribed initial order. It is proved by a different mechanism. This package proposes additional results for the same problem.

The trajectory-law framework and the background on optimization are discussed in [the enclosure proof](enclosures.md). For methods based on residual estimates and power series, see [Morosi and Pizzocchero](https://arxiv.org/abs/1104.3832) and [Morosi, Pernici and Pizzocchero](https://arxiv.org/abs/1203.6865). No priority for those methods or for the cyclic sine field is claimed.

For the branching theorem we rely on [Hou, Wang and Yang](https://arxiv.org/abs/2509.25116v3) and distinguish [Albritton, Bruè and Colombo's forced gluing](https://arxiv.org/abs/2209.03530). The [whole-space formalization](https://arxiv.org/abs/2612.04720) concerns the external input. Compare other whole-space constructions by [Hou, Qin, Song and Zhang](https://arxiv.org/abs/2611.06117) and [Buckmaster, Coiculescu and Li](https://hexagonmath.org/pdf/2611.00143v1). No worldwide priority claim is made.

## Reproducibility

From this folder run the following two commands. The first requires Python 3.9 or later with the standard library only. The second uses NumPy and is a separate floating-point consistency test.

~~~sh
python3 -I -B verify.py
python3 -I -B crosscheck.py
~~~

Compare the first output with [verification.txt](verification.txt). It checks finite interpolation identities through order 12 and generates rational Fourier coefficients, upper bounds on the residual, and strict numerical endpoints. The second computation evaluates advective derivatives on a physical grid, with angular frequencies through 16 represented on 36 points in each coordinate. It does not certify the bounds.

For the seven algebraic lemmas, run the following from a Mathlib checkout with Lean 4.35.0, using the path to the supplied [Closure.lean](Closure.lean). See [lean-check.json](lean-check.json) for revision and output.

~~~sh
lake env lean /path/to/Closure.lean
~~~

There is no registered PC-714 checker. The calculations do not formalize the PDE, the gluing argument, path-law compactness or arbitrary-order interpolation. See the [work log](log.md) and [selected verification trace](trace/trajectory.jsonl). Check the extract locally with the following command, which never executes commands stored in the trace.

~~~sh
python3 -I -B trace/replay.py
~~~
