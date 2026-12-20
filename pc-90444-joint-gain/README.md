# Exact zero-error PPT rates and a strict joint gain

Denis Titov · Independent researcher · [PC-90444](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90444)

**Partial result.** With the rank-two qutrit support and the pure ancillary state of [the proof](proof.md), the separate rates fall short of the joint asymptotic rate by log2(10659/10498) bits per pair at a rational example. Section 2 gives a rectangular family with exact rates at all powers. Efficient evaluation on every support is open.

Run `python3 -B check.py` here using Python 3.9 or later. No external packages or network access are required. The script realifies Gaussian-integer matrices, uses exact fractional pivots, and verifies the order and norm conditions directly in dimensions 9 and 36. It also detects failure of the naive relaxed effect. The formulas at all parameters and the tensor-power step require the written proof.

- [Output](checks.txt) and [test](check.py)
- [Scope, sources and internal review](review.md)
- [Technical log](log.md) and [selected UTC record](trace.jsonl)
- [File digests](SHA256SUMS)

There is no official checking program listed on this card. Independent mathematical review requested.
