# PC-12686 reproduction

Read [proof.md](proof.md) for the theorem and [review.md](review.md) for the comparison and limitations. Run `python3 -I -B check.py` with Python 3 and NumPy installed. No network or data files are needed. Compare with [checks.txt](checks.txt), allowing last-digit differences between numerical libraries. The graph enumeration goes through eight sites. The direct two-site calculation includes the joint jump matrices and drift. The remaining quotient values are analytic bounds.

The public problem uses expert review. These are internal tests. [log.md](log.md) and [trace.jsonl](trace.jsonl) provide a selected technical record. [SHA256SUMS](SHA256SUMS) covers the other files.
