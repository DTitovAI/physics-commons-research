# Problem 39 | Plane Couette stability

**Partial result.** For the separated force bounds of [the manuscript](proof.md) the stationary obstruction applies to every real Reynolds number from 500.89 onward. The [converse](converse.md) locates the limit of the common-budget trial-field criterion within 0.01. The exclusion concerns a sufficient proof method. The physical stability threshold and the benchmark target at 400 remain unresolved here.

## Files and tests

* [Sources and comparison with Irwin and Chen](sources.md).
* Run `python3 -IB verify.py` with Python 3.9 or newer and assertions enabled. Compare [checks.txt](checks.txt). This is the rational certificate.
* In a Python environment with NumPy, run `python3 -B crosscheck.py` and compare [crosscheck.txt](crosscheck.txt). The optional diagnostic parses the trial vector in proof.md. Small differences from floating point are possible.
* [Projection.lean](Projection.lean) and its [local report](lean-report.json) concern seven supplementary lemmas. The remaining arguments need mathematical review.
* [Selected technical record](actions.jsonl) and [replay script](replay.py). Use `python3 -IB replay.py` to reconstruct the tracked files in memory and verify hashes. The intermediate filename new.txt in the record is checked against the final checks.txt.

The record is a UTC selection of public-source checks, summarized exploration, file edits and local tests, including the earlier trial at 502. It contains normalized inputs, outputs and file digests. Exploratory computations are summarized. The record covers the text and program files, with its own export and the typeset reading copy outside the reconstruction. No official score is claimed.
