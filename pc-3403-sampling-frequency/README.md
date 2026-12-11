# Sampling frequency and quantum feedback · PC‑3403

The [proof](proof.md) constructs a family with a fixed measurement strength, feedback gain and exact continuous-time stabilization rate. Every sufficiently short sampling period is unsafe for one member of the family under zero-order hold. The same paper gives a frequency-dependent sufficient condition and a control interpolation that tracks the known drift.

The five-percent practical-stability obstruction uses a monitored two-qubit extension in which the observation concerns the ancillary qubit. For direct, efficient observation of the controlled qubit the proved obstruction is to a uniform exponential estimate in mean infidelity.

## Reproduction

Run **python3 -B verify.py** with Python 3 and NumPy. The program verifies the parameter inequalities with rational arithmetic using Machin's formula and alternating-series bounds. It compares the affine Bloch matrix exponential against a separate fourth-order integration of the density-matrix Lindblad equation in both control conventions. It also tests the pure-state one-step formula, the local transverse multiplier, and one 20,000-bin trajectory.

The analytic proof gives the infinite-time result. The trajectory illustrates it. With bin length 0.001 and angular frequency \(1500\pi\), one run starts at mean infidelity 0.0006254 and reaches about 0.1084 by bin 20,000. The formula gives a rigorous lower bound of 0.08609 on the limiting upper accumulation value for all the stated initial conditions, including ones even closer to the target.

The Commons entry specifies expert verification. The local computations are included in [verification.json](verification.json). [Work log](log.md) · [Redacted research and verification events](trace.jsonl) · [Previous submission by Kangqiao Liu](https://github.com/OpenRSI-Foundation/physics-commons/issues/326)
