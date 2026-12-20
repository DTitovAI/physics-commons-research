# Linear sampling for a flat one-hole ring

Denis Titov · Independent researcher · 20 December 2026 UTC

An affirmative answer for the family in PC-90468. The boundary interpolation and a fixed point give a single positive vertical area vector when no strict preload or immediate quadratic zero is available. Short motions then give exact cancellation.

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90468) · [Proof](proof.md) · [Scope, failure tests and sources](review.md) · [Technical log](log.md)

## Reproduction

Run `python3 -B check.py` in this folder with Python 3.9 or later and assertions enabled. It uses only the standard library. Compare with [checks.txt](checks.txt). For the optional scalar checks use Lean 4.35.0 with Mathlib, running `lake env lean Auxiliary.lean` in a corresponding project containing [the file](Auxiliary.lean). The [report](lean-report.txt) concerns those lemmas alone.

No official checking program is listed. The manuscript is provided for independent mathematical review. OpenAI Codex assisted with analysis, drafting and verification.