# PC-13735 · Fixed-resource quantization

The [proof](proof.md) shows that the exponential of minus twice the Levin–Wen entropy lies in a finite algebraic set at fixed reference dimensions. It uses a product of separated annulus marginals, the first variation of zero CMIs, a Markov completion and real quantifier elimination. See [scope and sources](review.md) for the distinction between fixed and unbounded resources.

Run in this directory with Python 3 and NumPy (tested with Python 3.12 and NumPy 2.3.5).

    python3 -B check.py

[Recorded results](checks.txt) check finite contact patterns, stationary states and one failed stationarity test, up to floating point differences. This code does not enumerate the full spectrum or certify the theorem. See the [work log](log.md), [selected technical record](trace.jsonl) and [hashes of the seven other files](SHA256SUMS).
