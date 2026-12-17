# Testing dual-cascade dissipation with a signed cubic observable

Denis Titov · Independent researcher · [PC-5493](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5493) · Partial result

The two unwanted losses in stationary stochastic SQG vanish together exactly when one signed cubic transfer, tested with $(1+\Lambda)^{-1}$, tends to its forcing ceiling in relative terms. For small total leakage $W$, a whole interval of scales must have nonzero transfer. A symmetric trilinear estimate then forces a logarithmically growing sum of critical cubic moments and a quantitative separation from the sign-reflected field law in a weighted transport distance at every scale in that interval.

[Theorems and complete arguments](proof.md) · [Source comparison and work log](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

The necessary conditions do not construct the requested stationary family. The exact stationary shear illustrates failure of the transfer test. Positive two-endpoint budgets in the numerical checks are only a consistency test of the scalar accounting.

## Reproduction

Run `python3 check.py` with Python 3.9 or later and compare [checks.txt](checks.txt). Only the standard library is used. The script checks the leakage and multiplier algebra, signs and a finite scan of scale ratios. Run `lake env lean Algebra.lean` in a Lean 4.35.0 Mathlib environment with the file in its working directory. See the [auxiliary report](lean-report.txt). Those five checks concern polynomial or order relations. This task has no official checking program. The analytic estimates need independent mathematical review.
