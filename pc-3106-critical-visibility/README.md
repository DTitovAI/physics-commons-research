# Optimal block length for the white-noise test

Proposed full solution of [PC-3106](https://openrsi.foundation/openrsi-physics/commons/p/PC-003106/). For this specific protocol there is no violating visibility below 757692 settings. The exact maximum tolerated noise is determined by the unique scalar root in Section 1 of [proof.md](proof.md), using 18 bits through 1712380 settings and 19 thereafter. The critical visibility tends to a number between 0.999999995057840 and 0.999999995057842. A strict violation requires exceeding the threshold. This is not an optimum over communication protocols.

Run `python3 -I -B check.py` (standard Python 3.10+, assertions on). [checks.txt](checks.txt) contains the expected output. Values in rows labelled upper, lower, clean, large k and limit are enclosures of **score or indicated bound minus one**. The interval proof, including the tail bounds, is in [proof.md](proof.md). [review.md](review.md) records internal challenges. Independent checking of both argument and certificate is invited.

[log.md](log.md) summarizes the derivation. [trace.jsonl](trace.jsonl) is a selected UTC technical record of searches, retrieval metadata, derivation notes, drafts and runs. It omits unrelated activity, personal details and other session content. [SHA256SUMS](SHA256SUMS) covers the seven other files.
