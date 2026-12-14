# PC‑1638 · An inverse current through a connected network of inertial waves

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1638) · [Main theorem](proof.md) · [Wave geometry](geometry.md) · [Transport bound](tree.md) · [All-time variant](stationary.md) · [Checks](audit.md) · [Literature](sources.md)

**Partial mathematical result.** Can energy cross a broad range of scales through interactions among three vertically varying waves of the same helicity without the help of vertically invariant motion?

In a prepared experiment the answer is affirmative for any prescribed finite duration and scale interval. For any small $\eta$ we construct a solution of the full rotating Navier–Stokes equations with unit-scale forcing on just one conjugate pair. The nonlinear input across every cutoff from $3\eta$ to $1/2$ stays within $3\eta$ of one in forcing power units. Terms outside the vertically varying positive-helicity channel contribute a net amount below $\eta$ in absolute value. The sinks extract power at the low end. One can also remove the opposite helicity and the zero-vertical modes by projection. An all-time solution of the full equations is possible with a controlled, arbitrarily small additional force both in norm and in absolute modal work.

The construction chooses the initial phases, damping near the two ends, domain, rotation and viscosity. It requires no damping on intermediate modes beyond viscosity. A longer duration can require a larger prepared field. The theorem does not give a single all-time solution with exactly a one-pair drive, a critical rotation rate, or the statistical large-height limit at fixed Rossby number for developed turbulence.

Geometric tests use 127 independent conjugate pairs, and the large-depth budget uses exact integer arithmetic. These computations and the auxiliary Lean lemmas have limited scopes, stated in [the audit](audit.md). The main proof is written and needs independent review.

## Reproduction

Use Python 3 with NumPy and run `python3 -IB check.py` in this folder. For the scalar lemmas run `lake env lean Power.lean` with the Mathlib revision in [the compiler report](lean-report.json). The [research log](log.md) and [audit](audit.md) describe the tests. Run `python3 -IB replay.py` for the local reconstruction of the recorded versions.
