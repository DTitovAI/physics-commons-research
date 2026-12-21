# PC-677 · How much can exact crossing times force?

Denis Titov · Independent researcher · Partial analytical result

There is one two-level detector and one stationary target for which the joint distribution of a visit is already time-asymmetric. For any fixed number of crossings, the entire timed law through that depth can be matched by ergodic diffusions of arbitrarily small entropy-production rate. The complete record forces an explicit strictly positive rate and a diffusion attains it. An additional theorem quantifies how a bound on the microscopic reversal divergence of one visit changes the finite-depth answer.

The witnesses use a reversible internal phase convention, smooth degenerate diffusion, hidden odd variables, no uniform mixing time and a dimension that can increase with the depth required. They are separate from the all-even finite-state checker milestone.

- [Theorems and proofs](proof.md)
- [Earlier results, scope and internal review](review.md)
- [Development log](log.md) and [selected technical records](trace.jsonl)
- [Python checks](check.py) and [expected output](checks.txt)

Run `python3 -I -B check.py` from this directory with Python 3.9 or later. Only the standard library is required. The finite checks are illustrative and do not replace the analytical argument. File integrity can be checked with `shasum -a 256 -c SHA256SUMS`.

Text and data are offered under CC BY 4.0 and code under Apache-2.0.
