# Sharp log curvature of jamming probabilities on the open two-row ladder

**Denis Titov · Independent researcher.** Proposed complete computer-assisted solution to [PC-90400](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90400). The minimum is attained at length five with one empty column, uniquely. The interpolated log comparison proves strictness from length 2049, with a reproducible finite calculation through length 2048.

Start with [the proof](proof.md). [Run formulas](runs.md) give the coefficient representation, analytic correction for zero holes and the finite test. [Certificate](certificate.md) explains the uniform error bounds. See [scope and sources](review.md) for the comparison with the original proposal and tests of possible failures.

## Reproduction

In this directory with Python 3.12 and python-flint 0.8.0 run

```
python3 -B check.py
```

Keep assertions enabled. This runs the controls, [interval bounds](bounds.py) and [finite enumeration](finite.py). Compare with [checks.txt](checks.txt). All inputs are in the code. This is an internal certificate for a problem designated for expert review.

[Work log](log.md) · [Selected UTC technical records](trace.jsonl) · [Checksums](SHA256SUMS)
