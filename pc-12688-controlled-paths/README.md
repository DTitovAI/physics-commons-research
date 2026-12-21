# PC-12688 reproduction

Read [proof.md](proof.md) for the theorem and [review.md](review.md) for the comparison and limitations. Run `python3 -I -B check.py` with Python 3 and NumPy installed. No network or data files are needed. Compare with [checks.txt](checks.txt), allowing last-digit differences between numerical libraries. The example uses two controls, one path of length two and one of length one, nine coefficients carrying quantum words, and three pure control coefficients. The final readout concerns population averages.

The public problem uses expert review. These are internal tests. [log.md](log.md) and [trace.jsonl](trace.jsonl) provide a selected technical record. [SHA256SUMS](SHA256SUMS) covers the other files.
