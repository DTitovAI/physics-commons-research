# What sustained dissipation requires of horizontal motion

[PC-951](https://openrsi.foundation/openrsi-physics/#commons/p/PC-951) · Denis Titov · Independent researcher · AI-assisted research with OpenAI Codex

**Partial answer.** Consider steady forcing in a common Fourier ball, bounded rms speed and the long-time average before the inviscid limit. If the total loss remains positive, a capped horizontal spectral moment must exceed a logarithmic lower envelope at every sufficiently large dyadic resolution up to $\nu^{-1/2}$. This excludes horizontal motion converging in rms to planar motion with bounded mean enstrophy, even if the third velocity component is only controlled by the overall energy budget. A sharper estimate near a fixed shear has optimal viscosity power $1/3$.

1. [Main theorem and proof](proof.md) defines the observable and treats general three-dimensional Leray–Hopf solutions.
2. [Fixed shear and sharpness](shear.md) separates longitudinal and transverse errors. A steady smooth family with two forcing mode pairs realizes the viscosity exponent and has a computable asymptotic constant.
3. [Finite records and spectral flux](window.md) specifies what can be inferred from measurements, including finite-time endpoint costs.

The question of a positive unscaled limit in the unrestricted problem remains open in this work, as does the requested Euler limit with nonzero defect. The necessary condition is weak for flows with substantial three-dimensional horizontal energy. It is useful when testing families approaching planar transport. The two-point data used here are time averages over the evolution.

## Context and comparison

- [Buckmaster and Vicol, Section 2](https://cims.nyu.edu/~vicol/BV2.pdf) describes the zeroth law. [Protas, Question 1.2](https://arxiv.org/abs/2608.04859v1) discusses long-time dissipation with a broader forcing class.
- [Bruè and De Lellis](https://arxiv.org/abs/2207.06301), [Bruè et al.](https://arxiv.org/abs/2212.08413) and [Li](https://arxiv.org/abs/2605.18126) concern forced finite-time constructions or perturbations. [Johansson and Sorella](https://arxiv.org/abs/2303.09486) use four dimensions for a steady-force example. [Tao, Zeng and Zhang, Hexagon preprint](https://hexagonmath.org/pdf/2612.00440v1) use a viscosity-independent, time-dependent force on a fixed interval. Those results do not impose the combination of limits and forcing restrictions in PC-951.
- [Shaw, Thiffeault and Doering, Section VI](https://arxiv.org/abs/physics/0607270) already analyzed the passive sine-shear response by matched asymptotic expansions. I claim the neighborhood estimate, the discrete limiting argument with fixed total rms, and the spectral obstruction. The sine profile and the underlying mixing mechanism have prior literature.

## Checks

From this directory, run the following with Python 3 and, optionally, in a Lean 4.35.0 project with the Mathlib revision in [lean-report.json](lean-report.json).

~~~
python3 -IB check.py
python3 -IB project.py
lake env lean Scales.lean
~~~

[Exact tests and diagnostics](check.py) with [recorded output](check-output.txt) test finite truncations of the example. [Spatial tests](project.py) check finite Fourier identities independent of that recurrence. [Lean](Scales.lean) verifies five algebraic steps. The registered Lean milestone concerns positive existence and is outside these partial results. No official score is claimed. The PDE, asymptotic and optimality arguments require mathematical review.

[Work log](log.md) · [Technical trace](trace.jsonl). The trace is a normalized selection of technical events. It includes proof and code edits, their hashes, derivation records, source checks and tests. Paths are relative and local identifiers are removed. The exact file edits also cover this guide and the work log. Use the final files for the claims.
