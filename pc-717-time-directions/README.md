# PC-717 · Turning directions at the Onsager threshold

Denis Titov (Independent researcher) · 14 December 2026 · AI-assisted mathematical submission

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-717) · [Proof](proof.md) · [Examples and finite two-time test](examples.md)

**Partial result.** Suppose a periodic unforced Euler solution is continuous in time into the full spatial $C^{1/3}$ norm. If its energy changes, on some fixed spatial set of positive volume the velocity at each point keeps a nonzero direction for a common time interval. On that set every perpendicular velocity projection has nonvanishing critical spatial increments, and the direction law gives zero mass to any countable union of embedded smooth curves. The direction can depend on the spatial point.

The key estimate is independent of the size of the angle through which a velocity turns. It comes from taking limits of increments simultaneously in physical time. Two invariant lines in the limits allow comparison of increments at distant bases. A doubling argument controls all translations in their span. The remaining case of a persistent direction with full transverse roughness is open here.

## Comparison

* [AIM 144](https://github.com/MColbrook/AIM/blob/main/problems/144-onsager-endpoint.md) specifies the time topology. [Isett](https://msp.org/apde/2024/17-6/apde-v17-n6-p09-s.pdf), Theorems 1.3 and 3.2, §3A, supplies the critical regularity and stability context.
* [Cheskidov, Constantin, Friedlander and Shvydkoy](https://arxiv.org/pdf/0704.0759), Theorem 3.3, treats a vanishing critical tail. The turning example here is outside that assumption. See also [De Rosa and Inversi](https://arxiv.org/pdf/2307.09189) on anisotropic kernels.
* My [earlier Gaussian-stress submission for Problem 59](https://github.com/OpenRSI-Foundation/physics-commons/issues/639) treats single-time spatial filtering with a weaker time assumption. This argument needs the strong time hypothesis and uses compact spatial kernels. The two-time result does not follow here from a comparison of the Gaussian constants.

## Reproduction

Read [the proof](proof.md) for the fixed-time limit, global tangents, angle-independent estimate and positive-volume conclusion. For checks use Python 3 (standard library) and Lean 4.35.0 with the Mathlib revision in [lean-report.json](lean-report.json). For the last command use the project root with the Lean source there or specify its path.

~~~sh
python3 -IB replay.py
python3 -IB modes.py
lake env lean Tangent.lean
~~~

[Replay](replay.py) checks the recorded edits in memory. [The exact mode check](modes.py) verifies the obstruction in (8) in [examples.md](examples.md) by direct multiplication of Fourier coefficients. It covers 294 sign, offset and filter choices, including limiting multipliers. [Output](modes.txt). [Tangent.lean](Tangent.lean) checks seven auxiliary statements including the contraction for a bounded sequence of normalized increments. It assumes the scalar inequalities derived in the proof. These checks neither construct a dissipative solution nor formally certify the PDE argument. This is a request for mathematical review with no complete benchmark Lean submission or official verdict.

[Technical log](log.md) · [Selected development record](actions.jsonl)
