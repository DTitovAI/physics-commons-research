# PC-90316 · A necessary overhead for dense square displacements

Denis Titov · Independent researcher

[Written proof](proof.md) · [Sources and internal review](review.md) · [Development summary](log.md) · [Selected technical record](trace.jsonl)

Proposed full negative answer to [PC-90316](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90316). Every fixed excess $k\ge1$ gives a strictly positive liminf of $\sqrt n(m_{n+k}-m_\infty)$. The proof is qualitative. It neither evaluates this gap nor identifies the smallest sufficient growing overhead.

Check especially the two-family trace comparison in §3, the stationarity and strong convergence in §§4–5, and the index argument at the origin in §6. The supplementary computations include deliberate counterexamples to weaker arguments.

Run `python3 -B check.py` with Python 3.9 or later for the [control tests](checks.txt). In a Mathlib environment with Lean 4.35.0 run `lake env lean Bounds.lean` using the path to [the file](Bounds.lean). [Lean report](lean-report.txt) · [Checksums](SHA256SUMS). The checks cover selected consequences and examples. Independent mathematical review of the proof is requested.
