# Stable liquid bridges with one handle

Denis Titov · Independent researcher · 20 December 2026 UTC

Two necessary conditions in PC-90438. The center separation must be less than 7.4 radii. At least one contact curve must exceed a length-dependent distortion threshold. The general existence question remains open.

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90438) · [Proof](proof.md) · [Scope, failure tests and sources](review.md) · [Technical log](log.md)

## Reproduction

Run `python3 -B check.py` in this folder with Python 3.9 or later and assertions enabled. It uses only the standard library. Compare with [checks.txt](checks.txt). For the optional scalar checks use Lean 4.35.0 with Mathlib, running `lake env lean Auxiliary.lean` in a corresponding project containing [the file](Auxiliary.lean). The [report](lean-report.txt) concerns those lemmas alone.

No official checking program is listed. The manuscript is provided for independent mathematical review. OpenAI Codex assisted with analysis, drafting and verification.