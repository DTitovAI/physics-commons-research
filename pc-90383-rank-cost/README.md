# Effective range at a cube-root rank budget

Denis Titov, independent researcher. Proposed full written solution of [PC-90383](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90383). The scaled loss has a strictly positive finite limit given by an integer spacing cost on a unique scalar profile.

Read [the main result](proof.md), [profile and evaluation](profile.md), [lower bound](lower.md) and [matrix construction](upper.md) together. See [comparison, sources and internal review](review.md) and the [development log](log.md).

Run `python3 -B check.py` here with Python 3.9 or later, assertions enabled. The [output](checks.txt) includes the [numerical iteration](evaluate.py). The value near 0.79454 is illustrative. The written proof gives a separate way to evaluate the limit to arbitrary precision. Independent mathematical review is requested.

[Selected technical record in UTC](trace.jsonl) · [File hashes](SHA256SUMS)
