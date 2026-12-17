# A reciprocal-length error bound for the LTI gap SDP

Denis Titov · Independent researcher · [PC-90208](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90208)

For the exact hierarchy on the card and its unique injective MPS class, the proposed bound is $0\le\Delta-\gamma_n\le C/n$ for all sufficiently large $n$ with model-dependent constants. [Qingyun Qian, issue 2283](https://github.com/OpenRSI-Foundation/physics-commons/issues/2283) already proposed convergence and a bound of order $(\log n)/n$. Sections 3–6 supply the rate improvement. No sharpness or computable universal constant is claimed.

[Written proof](proof.md) · [Comparison and internal audit](review.md) · [Development notes](log.md) · [Selected technical record in UTC](trace.jsonl)

Run `python3 -IB check.py` from this directory with Python 3 and NumPy. Compare [checks.txt](checks.txt) ignoring terminal blank lines and allowing platform rounding in the printed norms. Exact counts and finite examples test intermediate steps. For optional scalar checks run `lake env lean Bounds.lean` from a compatible Mathlib project with the source path adjusted to this file. See [Lean report](lean-report.txt). [SHA256SUMS](SHA256SUMS) covers the remaining files.

The technical record includes selected sources, summarized mathematical steps, file versions and local verification events. The final files supersede intermediate drafts. The proof of the thermodynamic statement is written and awaits independent review.
