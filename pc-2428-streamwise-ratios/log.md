# Technical development record

14 December 2026, UTC. The [action file](actions.jsonl) is a normalized selection of technical operations, including source digests, calculation notes, file edits, tests and reports. Times denote recording of entries. Some summaries cover preceding work. Local identifiers are removed or marked inline. This is not a full session export.

* 14:25–14:28. Compared the problem with the logarithmic structure function analogy, spectral models and the role of small divisors in deconvolution. Evaluated the inverse Mellin multiplier. Identified the frequencies invisible to a single fixed ratio.
* 14:29–14:30. Derived the finite-window bound by local periodization and Fourier testing. Added the algebraic choice of ratios, the counterexamples and their kinematic realizations. Corrected the root used for three extra log steps to the fourth root of 2.
* 14:30–14:31. The first numerical range for the scaled Fibonacci check was too large by a factor of two. Recomputed the leading constant from the exact multiplier, corrected that test and reran it. At the first resonant frequency the finite-spectrum cosine integration gave about 0.0000000021 for the first ratio and 0.7759678927 for the second.
* 14:31–14:32. Ran five auxiliary Lean checks for the arithmetic bounds and the use of local rotations.
* From 14:46. Added a second inverse argument with one-sided kernels under monotonicity of the ordinary spectrum. Verified that the sharp rate tests permit this monotonicity, and distinguished the spectral direction in the pipe work. Reviewed related sources and catalog scope.

Commands from this directory are `python3 -IB check.py`, `lake env lean Ratios.lean` with the recorded Mathlib environment, and `python3 -IB replay.py`. No official checker score is claimed.
