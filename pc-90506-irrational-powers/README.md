# PC-90506 · Irrational powers

For each fixed irrational exponent and fixed finite dimension, the proposed bound on the size of every positive restriction is finite, hence every minimizing support is finite. The argument uses signed power series, a marked scalar functional and descent through complex projective charts. It leaves the general small-denominator rational case open. This is an expert-review problem. [Park's analysis of the remaining gap](https://arxiv.org/abs/2610.40475) is a starting point.

The [proof](proof.md) contains the argument and the [review](review.md) lists related sources, limitations and adversarial checks. Run the standard-library diagnostics from this folder with assertions enabled.

```sh
python3 -I -B check.py
shasum -a 256 -c SHA256SUMS
```

Compare stdout with [check.txt](check.txt). These diagnostics are finite tests. The mathematical claims require independent review. See [work log](log.md) and [selected UTC technical events](trace.jsonl).
