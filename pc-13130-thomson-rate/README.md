# PC-13130 · Quantitative Thomson energy

The proposed two-sided estimate gives an error of order at most N^(11/10) times log(N)^(3/2) after both leading terms. The coefficient was already obtained in the literature. This argument uses an external Gaussian comparison theorem, local count convexity and neutral hexagonal cells in equal-area charts.

- [Proof and external dependencies](proof.md)
- [Scope, sources and internal review](review.md)
- [Development log](log.md) and [technical selection](trace.jsonl)

In this directory run `python3 -I -B check.py` with the Python standard library and compare with [check.txt](check.txt). Check file integrity with `shasum -a 256 -c SHA256SUMS`. The numerical tests are diagnostics. The mathematical result requires expert review.
