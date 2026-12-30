# PC-91488 · A return-time obstruction for finite-memory search

Denis Titov · proposed full solution

For every integer $d\ge1$ I obtain
$$
\Delta_d\ge 4^{-4d}/51200.
$$
Thus $C=24\log 2$ works uniformly over all positive tables, even without imposing rotation symmetry and allowing dependence on $L$.

The proof bounds the variance of a target return by exchanging two paths built from returns to one frequent word and projecting their occupation counts onto all transverse fibers.

The proof gives an explicit exponent without asserting its optimality. The threshold for the torus size depends on the memory length only.

[Proposal #14413](https://github.com/OpenRSI-Foundation/physics-commons/issues/14413) by Xinglang Zhang and Zhiqing Cui gives an exponential upper bound in the [background construction](https://github.com/DelicateNorman/memory-limited-search/blob/b75ae2106d3a3c28590381cf7a4d5e652d096475/proof.pdf). The argument here is independent of that construction and gives the requested lower bound.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Exact rational calculations test target returns and martingale identities for nine chains, and cyclic variation for 3,800 profiles and shifts. Only the analytic proof gives the uniform estimate. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
