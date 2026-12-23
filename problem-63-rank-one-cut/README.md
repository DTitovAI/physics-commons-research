# Problem 63 · An arbitrary interior behind a rank-one cut

For two marked edges of an unrooted random forest, suppose the activities between their endpoints and the remaining vertices form a matrix of rank at most one. We obtain an explicit nonnegative Rayleigh gap without restrictions within either side of the cut. This is a partial result. It excludes a positive covariance in this class. No counterexample is supplied.

The [main proof](proof.md) replaces a possibly dense interior by independent vertices for the required terminal sums. It uses a marked forest determinant, real-rootedness and a four-terminal identity. [The earlier product calculation](product.md) gives separate quantitative gaps on a narrower class.

## Attribution

Scott Schubr, [*Stable stars, rank-one replacement and negative edge correlation in random forests*, first edition, 20 November 2026](https://doi.org/10.5281/zenodo.24404885), [second edition, 16 December 2026](https://doi.org/10.5281/zenodo.25314130) (LO-2026-0160), also [LO-2026-0158](https://doi.org/10.5281/zenodo.24472576), has priority for the replacement and overlapping signs. The [curator's comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/5208#issuecomment-7981598475) identifies Corollary 4.1 and Theorem 4.2 for exact rank-one replacement, Theorems 2.2 and 3.1 for incident-edge nonpositivity on arbitrary positively weighted graphs and strictness exactly on a common cycle, and Theorem 6.1 via Theorem 5.3 for strict negativity on product-weighted complete graphs. Equation (20) there gives a different lower bound. The contributions here are the direct determinant and differentiation proof without Grassmann variables, the short spectral decomposition for four terminals, and the explicit quantitative bounds in [the product calculation](product.md). No priority for those sign results is claimed.

For comparison, combine Schubr's rank-one replacement theorem with Bo Chen's [#782](https://github.com/OpenRSI-Foundation/physics-commons/issues/782). Replacement preserves the marked partition sums up to a common positive factor, so it preserves their covariance sign. The reduced graph has independent exterior sites and retains the arbitrary terminal edges. Each positive site weight multiplies the same terminal vector. Thus two positive columns give at least two such sites, each with four positive spokes when the four rows are nonzero. This is exactly the strict case of #782. The weak sign covers degeneracies. The four-terminal sign and the stated strictness therefore follow already by composition. Yohtaro Soga's [10 December supplement to #150](https://github.com/OpenRSI-Foundation/physics-commons/issues/150#issuecomment-7586051210), [accepted on 11 December](https://github.com/OpenRSI-Foundation/physics-commons/issues/150#issuecomment-7625955618), covers rank-one $K_{4,n}$ for $n\ge2$ with positive ordinary weights and independently chosen marked weights.

This update records priority after the original derivation. The cut-off for mathematical inputs is 10 November 2026. The December issue statements, the bibliographic records and the curator's theorem references are used here to compare scope only. The proof does not invoke the later papers or later Commons results.

## Reproduction

Use Python 3. Run from this folder. Only the symbolic identity check needs SymPy (tested with 1.14.0). The remaining checks use the standard library.

```sh
python3 -B identities.py
python3 -I -B cut.py
python3 -I -B verify.py
python3 -I -B /path/to/check.py submission
```

Obtain the official checker from the [Problem 63 package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-arboreal-gas-correlation/tree/main/task). Its output on the seven-vertex control appears in [check_output.txt](check_output.txt). It certifies the exact negative sign of the control numerator and gives zero points. The general proof requires mathematical review.

For sources, scope comparisons and test details see [review.md](review.md). [log.md](log.md) and [trace.jsonl](trace.jsonl) give a selection of development records. The latter is incomplete. The final statements supersede exploratory calculations.
