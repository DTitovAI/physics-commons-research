# PC-90375 · Constant loss in a two-copy homodyne construction

Denis Titov · Independent researcher

For independent copies of an identical pure state I give a family with total difference overflow probability at most $C\exp[-(16G/\pi)m^2]$ for large real $m$. A short translation average and a cosine factor damp the two representations at their endpoints. Hard clipping localizes the defect of the recurrence. A uniform midpoint estimate and a small reserve in the degree control its transition. The [proof](proof.md) refines the construction of Zhang and Cui. They already report the leading exponent.

The [comparison](comparison.md) proves logarithmic growth of the scaled cost of the old pulse on a sequence of thresholds. It also estimates the trace in the earlier finite converse. The optimal prefactor remains open. See [sources and audit](review.md), [work log](log.md) and [selected development record](trace.jsonl).

Run from this directory using Python 3 with mpmath 1.3.0. Tested with Python 3.12.14.

    python3 -B check.py

Compare with [the diagnostic output](checks.txt). These are finite tests. No optimizer, external dataset or machine verifier is needed to read the argument.
