# PC-3141 · Godunov error for straight-line systems

Denis Titov · Independent researcher · assisted by OpenAI Codex

**Proposed full solution** of the [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003141/). For integrable initial data with sufficiently small total variation, the upwind Godunov scheme with equal time and space steps satisfies

$$
\|u_h(t)-S_t\bar u\|_1\le C(h+\sqrt{th})\,\operatorname{TV}(\bar u).
$$

The system is conservative and strictly hyperbolic, its genuinely nonlinear fields have straight integral curves, and all speeds are strictly between 0 and 1. The constant does not depend on the time, mesh size, number of shocks or the initial integral norm.

[Proof](proof.md) · [Internal review and previous work](review.md) · [Research log](log.md) · [Selected technical records](trace.jsonl)

The comparison uses two numerical solutions on unrelated grids. On each update, waves in the same family cancel in the signed transport defect. We charge the remaining errors against a weighted interaction sum. A random choice of which grid advances makes the spatial differences cancel to first order in the averaged comparison. No randomization of the numerical output is required.

The proof uses [Bressan and Jenssen, Theorem 2](https://www.researchgate.net/publication/228682835_Convergence_of_the_Godunov_Scheme_for_Straight_Line_Systems) to identify the limit. The [question suggested by Bressan and Yang](https://arxiv.org/pdf/math/0307141) concerns the corresponding discrete rate. The hypothesis comparison with [Leotta](https://arxiv.org/pdf/2506.13221) is in the review.

## Reproduction

No official checking program is listed. The proof is analytic. For supplementary tests use Python 3.9 or newer with the standard library, from this directory.

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

The combined expected output is [checks.txt](checks.txt). The first script uses rational arithmetic. The other uses 60-digit arithmetic with explicit tolerances. Neither is a formal verification. The [manifest](SHA256SUMS) lists the hashes of the eight other files.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
