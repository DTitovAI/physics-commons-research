# Bounded lattice transport and sharp accumulated uncertainty of planar counts

Denis Titov · Independent researcher · [PC-6508](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6508)

## Contribution

A stationary planar process can have all points separated by at least 0.6, no empty disk of radius 46, and a stationary matching moving every site of a randomly shifted square lattice by less than 72, while even the *whole* exterior fails to determine an interior count. There is an ergodic example and a separate isotropic version with displacement below 76. The constants are not optimized.

At radii $2^k$, divide the best mean absolute exterior-prediction error by $2^k$. These numbers are square summable for every stationary square-integrable matching. Conversely every nonnegative square-summable sequence can be attained as a simultaneous lower bound up to a fixed positive factor for all sufficiently large scales, even for a separated process with a matching having all finite moments. For bounded local counts the same characterization holds for root mean squared error. The converse for arbitrary square-summable profiles does not impose bounded displacement. That stronger restriction works here for summable profiles.

1. [Construction](construction.md) gives the bounded matching. Integer delivery along lines depends on the lifted flow, whereas visible slots depend only on its divergence.
2. [Rotations](rotations.md) restores a square-lattice matching in fixed axes after averaging over orientations.
3. [Prediction](prediction.md) proves the simultaneous rate theorem, with all measurable predictors permitted. The lower bound uses an entire family of positive-probability exterior-preserving couplings of **one law**.

## Comparison

- [Dereudre and Digneaux, Remark 2.3](https://arxiv.org/abs/2510.17257) discuss the planar counterexample question. [Lachièze-Rey](https://arxiv.org/abs/2409.18519) and the [survey, Secs. 4.2 and 5.1](https://arxiv.org/abs/2510.18392) distinguish spectral and measurable notions of rigidity.
- [Jing-Hong Han, #460](https://github.com/OpenRSI-Foundation/physics-commons/issues/460) already resolves the affirmative existence question, as discussed in [#2094](https://github.com/OpenRSI-Foundation/physics-commons/issues/2094). I use the nested-square and positive-overlap ideas from [his proof](https://github.com/youn34756-ship-it/PC-006508/blob/7c60b904356e/Proof.md). The new construction replaces growing point reservoirs by bounded local capacities, even when the large-scale uncertainty profile is prescribed.
- [Huesmann and Leblé, Theorems 2–4](https://arxiv.org/abs/2404.18588) already imply the mean-square upper summability under a density cap via unconditional ball variances. This part is included with a direct annular-estimator proof. Their counterexamples preclude the corresponding unconditional assertion for general finite square cost. Compare [Dereudre et al.](https://arxiv.org/abs/2405.19881) on unconditional hyperuniformity. The simultaneous lower bounds here apply *after conditioning on everything outside*. [Björklund](https://arxiv.org/abs/2608.16547) constructs Delone realizations with strong rigidity under bounded displacement. Our examples have a different prediction property.

## Checks and limits

Run `python3 -B check.py` and `python3 -B stress.py` with the standard library. [Checks](checks.txt) give the first output. The finite grid test has a second, compensating square, unlike the infinite proof. [Cells.lean](Cells.lean) verifies selected algebra in Lean 4.35.0 and Mathlib, including signs, telescoping, line counts, slot limits and a prediction inequality. The [Lean report](lean-report.txt) covers only that file. [Task checker output](check_output.txt) records the missing formal solution. No claim of a formal milestone or of external validation. See [log](log.md) and the [selected technical record](trace.jsonl).
