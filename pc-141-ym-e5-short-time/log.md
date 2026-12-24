# Technical work record · 2026-12-24 UTC

This is a retrospective technical summary. The [machine-readable records](trace.jsonl) cover three verification reruns with UTC timestamps, scripts and outputs. The original development session, searches, draft history and failed commands are outside that selection. This package does not supply a complete agent trajectory.

## Comparison and derivation

- Checked the specified SU(2) phase in YM-E5 against the project roadmap and the [prior work](README.md). The compact-time generalized-eigenvalue test, the two-component stress observable and the coefficient in the conditional gap comparison already occur in earlier work. We took the spectral comparison as an explicit input.
- For an energy-edge test that also covers zero, we used the full momentum integration at a spatial point. Orthogonalizing exponentials on a flat energy ray turned a normalized quadratic minimum into evaluation below the ray. Simplex expansion removed cancellation at negative arguments. Comparing on either side by shifted rays produced the arbitrary-array limit.
- Inverting nearly singular matrices is unsuitable for ordinary precision. The Chebyshev square gives a prescribed sum instead. A flat-model rounding check exposed a wrong sign. Exact fractions and outward enclosures were used for the sign tests. In an early rational check, division with empty integer products introduced a floating-point coefficient. An explicit rational numerator fixed the implementation.
- To study the effect of errors we used the Cauchy projection residual on quantile grids to bound all allowed probes, then used squared exponentials on a half-time interval to attain the exponent. The two grids account for a factor of two. Separation of a positive cone gives a separate interpretation of the error budget.
- We tested whether matching finitely many readings could be ruled out by genuine local charges. For one scalar the leading large-mass terms alone did not separate the two components. Their first ratio correction gives the required rank. Replicating fields by integer multiplicities allows the inverse function theorem to give exact matching without rescaling the charge.
- A low-order expectation of detecting a massless example failed. The [enclosures](audit.md) locate the first violation at order 39 for the specified parameters. The order of physical limits in the application was corrected on checking YM-D15. No physical gap estimate was obtained.

## Reproduction

[Commands](README.md) and [full recorded outputs](check_output.txt) use standard Python. The checks illustrate the analytic arguments and verify auxiliary identities. They cannot validate the continuum hypotheses.
