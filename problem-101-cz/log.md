# Work log · Problem 101

6 December 2026 UTC. Independent research by Denis Titov with an autonomous OpenAI Codex run. The [redacted activity record](trajectory.jsonl) gives the sequence of work. All times quoted as gate durations are dimensionless.

## Scope and comparisons

Read the Physics Commons instructions and catalog, screened the repository's open and closed submissions, and checked the public D24 summary and discussion #48. The task had already been solved at its milestone of 7.6. Our objective was to reduce the uncertainty in the actual optimum. Consulted the pre-cutoff research papers listed in the [README](README.md). Obtained the official statement and checking program only from the task area. Confirmed the verifier's Git object ID against release 263cedcc4359147a545d43a230c32969e28e6df0. We did not obtain the prior run's code, coefficients or trajectory.

## Lower bound search

1. Adapted our general polynomial and numerical linear algebra infrastructure to the two-sector time objective. Used two continuous phase symmetries, conjugation and time reflection. Tested spatial degrees 6 and 8, time degrees 2, 4, 6, 8 and 10, and several objective normalizations. The continuous-join runs tried first did not certify the desired improvement. Small positive floating-point gaps comparable with solver error were discarded.
2. Introduced independent polynomial traces on the two sides of each knot. Proved the sign of their difference with separate positive Gram blocks. Added admissible excitation bounds near the ends. Obtained exact local checks at 7.61, 7.611 and 7.6112.
3. The first 7.6113 candidate failed the first cell. Recovered the Gram coefficients by a weighted projection, added diagonal completions and computed the exact residual budget for each drift and jump. Redistributing the constant and linear clock terms led to a valid 14-cell proof at 7.6113.
4. Explored nonuniform meshes and refined time subdivisions. The 7.61135 searches did not produce a valid proof. Several 7.61133 candidates exhausted the rounding budget. This is a limitation of the attempts. Neither value is ruled out as a possible stronger lower bound.
5. Selected the 16-cell, degree-6-in-state, degree-8-in-time run at 7.61131. Retained its own numerical checkpoint at iteration 58. Embedded redundant charge blocks by pairwise product matching. The archived exact witness uses 19,155 squares and 331,065 input terms. Direct checking gives a strict lower bound of 761131/100000. No earlier iterations were submitted separately.

## Upper bound search

Used the antisymmetric phase shape in Locher et al. as an initial guess. Adjusted three parameters on a fixed grid, then optimized the duration with seven extra odd harmonics using SLSQP. At 4,096 pieces the numerical center had duration 7.611389401236. Rounded the first 2,048 phases to multiples of $10^{-12}$ and reflected them with the opposite sign. Two further phase directions and the duration form the three correction variables. Verified existence first by derivative estimates, then directly with an interval Jacobian over the full cube. The latter, self-contained test is included. It bounds the contraction factor by $4\cdot10^{-5}$ and proves the negative phase branch.

## Replays

Commands below start in the result directory. `CHECK` is an absolute path to the authorized task verifier.

```sh
python3 -I "$CHECK" submission
python3 -I audit_lower.py submission/certificate.json
python3 -I upper.py
python3 -I controls.py "$CHECK"
cd search
c++ -std=c++17 -O3 -dynamiclib kernel.cpp -o kernel.dylib
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B rebuild.py /tmp/cz-from-iterate
python3 -I "$CHECK" /tmp/cz-from-iterate
python3 -I ../audit_lower.py /tmp/cz-from-iterate/certificate.json
python3 -B pulse_search.py /tmp/cz-angles.txt
```

The unmodified upstream program gave A / L4 / 100 with the strict flag. The separate integer verifier confirmed all 16 cell inequalities, 15 joins and the terminal separation. The official program rejected an inflated terminal margin and an inflated square weight. The upper verifier rejected an all-zero phase list. Recovery from the archived numerical iterate produced a second valid proof with the same horizon and slightly different rounded coefficients. The phase reconstruction matched the archived integers. Search results are sensitive to numerical library and thread ordering. The archived exact inputs are sufficient for proof replay.

A further run with `python3 -B rebuild.py /tmp/cz-from-scratch --solve` started without the stored iterate. Its new rational certificate also passed the upstream checker and the independent integer replay at 7.61131.
