# Technical log · 26 December 2026 UTC

- Compared PC-8124 to Bialy, Mironov and Tabachnikov §§5, 6 and 8.1. A fixed harmonic caustic condition alone does not enforce rational rotation. Used periodic hexagons of a variable ellipse instead.
- Imposed horizontal half-turn symmetry with the last three heights repeating the first three. Reduced the coplanarity equations to three cyclic slope sums.
- Exploratory Runge–Kutta integration in the first angle, command python3 -B work/wire.py and longer-axis samples, suggested a sign change between 1024 and 1600. Replaced the sign test with a uniform angle inequality on a logarithmic time scale. The proof is analytic.
- Verified the two reflection seams by symmetry. Used an interior angular perturbation for the horizontal residual and a parameter interval with opposite signs for the vertical residual.
- Ran python3 -I -B check.py. The 450 planar samples and 132 exact basis-vector checks passed. Linear residuals rounded to six decimals were -0.577350, -0.006802 and 0.005599. A separate nonlinear diagnostic at initial height 0.00001 preserved their signs. Its one-step radial corrections gave residuals below 1e-10. The diagnostic uses a different parameter and bump, as described in the audit.

The trace is a selection of technical records. It omits some commands, drafts and intermediate outputs. Personal data and local environment identifiers are excluded.
