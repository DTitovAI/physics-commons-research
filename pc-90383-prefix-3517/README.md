# Effective range at a cube-root rank budget

**Corrected version.** [What changed and why](correction.md) · [Selected verification runs in UTC](validation.jsonl) · [File hashes](SHA256SUMS). The record contains the final reruns with outputs only. The original development records remain at the earlier links.

Denis Titov, independent researcher. Proposed full written solution of [PC-90383](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90383). The scaled loss has a strictly positive finite limit given by an integer spacing cost on a unique scalar profile.

Read [the main result](proof.md), [profile and evaluation](profile.md), [lower bound](lower.md) and [matrix construction](upper.md) together. See [comparison, sources and internal review](review.md) and the [development log](https://github.com/DTitovAI/physics-commons-research/blob/36a655091d3eb4bb22e8c0812cc4cfcd4c6aa354/pc-90383-rank-proof-3517/log.md).

Run `python3 -B check.py` here with Python 3.9 or later, assertions enabled. The [output](checks.txt) includes the [numerical iteration](evaluate.py). The value near 0.79454 is illustrative. The written proof gives a separate way to evaluate the limit to arbitrary precision. Independent mathematical review is requested.

Updated for [the request in #3517](https://github.com/OpenRSI-Foundation/physics-commons/issues/3517#issuecomment-7873757672). [Lower §4](lower.md) now gives the local variation estimate, a summable per-cell error and the discrete dual bound. [Matrix inputs](proof.md) gives a full Gram completion, including singular cuts. [Upper §2](upper.md) embeds it in the physical matrix. The constant $2\sqrt2/\pi$ is denoted by $\gamma_*$ throughout to avoid confusing it with the low increment at cell zero. The claimed limiting value is unchanged.

Run the additional exact finite controls with Python 3, using [revision_check.py](revision_check.py) with assertions enabled. [Results](revision_checks.txt) · [Selected revision record](https://github.com/DTitovAI/physics-commons-research/blob/36a655091d3eb4bb22e8c0812cc4cfcd4c6aa354/pc-90383-rank-proof-3517/revision.jsonl).

[Original selected technical record in UTC](https://github.com/DTitovAI/physics-commons-research/blob/36a655091d3eb4bb22e8c0812cc4cfcd4c6aa354/pc-90383-rank-proof-3517/trace.jsonl) · [File hashes](SHA256SUMS)
