# PC‑1639 · How the receiving wave changes a height threshold

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1639) · [Height theorem](heights.md) · [Nonlinear proof](proof.md) · [Linear test](linear.md) · [Checks](audit.md) · [Literature](sources.md)

**Partial mathematical result.** The problem concerns a possible critical surface for a turbulent split cascade. Here one can solve a more specific question in the full periodic rotating stratified Boussinesq equations. When can a pump steadily feed two waves on opposite sides of its scale? Does the answer for one receiving wave still apply if the wave can change direction?

1. For a chosen nearly vertical receiver, energy transfer starts continuously at two local boundaries as the layer height varies. Each vertical harmonic has its own interval. The endpoints are obtained from a linear instability and also from the nonlinear solution branch. The growth criterion in [Section 3](linear.md) gives the leading test on the actual horizontal lattice.
2. For **every sufficiently large height** an oblique choice of the receiver permits a nonzero split under the same drive and dissipation. The nonlinear solution includes all secondary harmonics. At the center the limiting fraction of the total injected power reaching the lower band is $(1-J_c/J)/\rho$, with $\rho=N/(2\Omega)>2+\sqrt3$ and $J_c=\gamma^2/\sqrt C$ as in (3). The result works with a force on velocity alone. The receiving horizontal wavenumber can tend to zero while the vertical one remains finite.

The second conclusion uses strong rotation and stratification, large horizontal size, sufficient amplitude, fixed positive drag and viscosity tending slowly to zero as specified in [the proof](heights.md). The single-direction nonlinear theorem uses a stated algebraic ratio or almost every ratio in the interval. The turning construction applies to every ratio in the stated interval. The same equations have an exact single-wave solution with zero nonlinear transfer. No claim is made about generic attraction, a purely downscale turbulent phase, a universal critical height, or expert confirmation.

The numerical files test finite approximations. The analytic argument supplies the all-mode estimates. Lean covers auxiliary algebra only. The selected technical record and in-memory replay are described in [the audit](audit.md).

## Reproduction

Use Python 3 with NumPy and run `python3 -IB check.py` in this folder. For the scalar lemmas run `lake env lean Windows.lean` with the Mathlib revision in [the compiler report](lean-report.json). The [research log](log.md) and [audit](audit.md) describe the tests. Run `python3 -IB replay.py` for the local reconstruction of the recorded versions.
