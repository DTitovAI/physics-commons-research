# PC-90335 · Passive rate bounds and separation from classicality-preserving channels

Denis Titov · Independent researcher

[Written proof](proof.md) · [Sources and internal review](review.md) · [Development summary](log.md) · [Selected technical record](trace.jsonl)

Partial result for [PC-90335](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90335). The proposed example answers (c) completely. In (a) the interval becomes $[1/3,1/2]$. In (b) the high-amplitude liminf is at least $1/3$ and the limsup at most $1/2$. The two optimal rates and existence of the amplitude limit are left open.

Check especially the failure state in §1, the truncation with no unconditional energy assumption in §2, and the conditional cat states of both parities in §3.

Run `python3 -B check.py` with Python 3.9 or later for the [control tests](checks.txt). In a Mathlib environment with Lean 4.35.0 run `lake env lean Bounds.lean` using the path to [the file](Bounds.lean). [Lean report](lean-report.txt) · [Checksums](SHA256SUMS). The checks cover selected consequences and examples. Independent mathematical review of the proof is requested.
