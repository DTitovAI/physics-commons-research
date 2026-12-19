# Research log · problem 36

Dates are UTC on December 19, 2026. Times are approximate milestones from the selected development record.

- 21:14–21:16. Implement the shape derivative and constrained fit. Compare with centered differences for a circular initial configuration. A discrete search missed a clearance restriction between sample points. Replace the active distance estimate by two-parameter local minimization.
- 21:17–21:22. First accepted design at Q = 2.320672e-9. Compare generated seeds, increase harmonic order progressively and use smooth extrema of curvature. The residual of seed 3 after refinement is smaller, but the conservative upper test on the arclength mean square fails.
- 21:25. Tighten the local constraints. Separation target 0.09509 is insufficient for the verifier's chord bound. At 0.09516 the complete check gives Q = 2.247474e-9. Keep the exact coefficients and currents, separately from the early runs.
- 21:27–21:31. Compute family responses by a second integration, test the separate convexity bound, estimate cross-resolution error and bracket the change of improvement status. Run all 16 corners at 260 ppm and the adverse corner at 261 ppm in the original program. Two common shifts at 260 ppm provide normalization controls. All currents are renormalized to the original convention before scoring.
- Regenerate from seed 3. Coefficients and currents match byte for byte. Repeat the original checker in isolated Python with NumPy 2.2.6. The verdict is stable including all numerical quantities except runtime. Matrix-product warnings are disclosed in the [readme](README.md). The derivation of the analytical box criterion and its numerical evaluation are distinct. We did not verify rounding in all points of the box.

[Technical selection](trace.jsonl) includes intermediate code, notes on failed attempts, portable commands and selected outputs. The timestamps indicate when the records were saved. Some outputs were collected later than the commands. The record omits exploratory commands, some intermediate versions, machine paths and the source task package.
