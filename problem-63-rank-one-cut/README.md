# Problem 63 · An arbitrary interior behind a rank-one cut

For two marked edges of an unrooted random forest, suppose the activities between their endpoints and the remaining vertices form a matrix of rank at most one. We obtain an explicit nonnegative Rayleigh gap without restrictions within either side of the cut. This is a partial result. It excludes a positive covariance in this class. No counterexample is supplied.

The [main proof](proof.md) replaces a possibly dense interior by independent vertices for the required terminal sums. It uses a marked forest determinant, real-rootedness and a four-terminal identity. [The earlier product calculation](product.md) gives separate quantitative gaps on a narrower class.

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
