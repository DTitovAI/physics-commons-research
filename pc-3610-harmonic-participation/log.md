# Work log (UTC, 2026-12-25)

* 05:35. Read the posed alternative and the cited nonlinear-optics sources. Chose two linear modes with fixed damping eigenvalues and varying participation. The initial plan used different on-site potentials for second and third harmonic generation.
* 05:38. Kept one potential for both. In the third harmonic the cascade changes the leading factor to 2A(2w)-1, whose imaginary part is positive on the band. Checked that dissipated power is a positive quadratic form with the same normalization as the output.
* 05:39. Direct physical-coordinate calculations versus projected formulas for seven density ratios gave 2730 comparisons with maximum scaled discrepancy below 4 times 10^-14. Tested imaginary-axis signs and fixed static values.
* 05:40. Derived sufficient local-moment conditions and tested how to break weaker conditions by adding a third population. Wrote the proof and identified the specific positive-weight representations ruled out by the example.
* 05:41. Tested the extra term from modes orthogonal to the two linearly driven modes in 80 cases. Maximum scaled error below 6 times 10^-16. See checks.txt for the numerical band samples.
* Reproduction in the material directory uses the command below. The task specifies expert verification. The accompanying technical selection contains the initial approach, the strengthening, development calls and checks.

    python3 -I -B check.py
