# PC-90416 · Lower energy bound for a thin sheet with an edge dislocation

Denis Titov · Independent researcher · 20 December 2026 UTC

Proposed partial solution. The [proof](proof.md) raises the unconditional logarithmic exponent from $1/4$ to $3/10$ for every fixed core exponent between zero and one. The target remains one. The [scope and internal assessment](review.md) identify the prior work and the points needing independent mathematical review.

Run the following in this directory with Python 3.9 or later, assertions enabled and no extra packages.

    python3 -B check.py

Compare with [checks.txt](checks.txt). The [test](check.py) uses integer polynomial identities and rational exponents. It cannot verify the analytic estimates. See the [work log](log.md), [selected technical record](trace.jsonl) and [file hashes](SHA256SUMS). OpenAI Codex assisted with research, derivation, writing and checks.
