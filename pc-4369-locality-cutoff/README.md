# How many copies suffice to detect a failure of sequential locality?

Denis Titov · Independent researcher · [PC-4369](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4369)

**Partial result.** No fixed finite number suffices, even with just four settings on Alice's side, four first settings and two second settings on Bob's side and binary outputs. For each copy budget the example can depend on that budget. With arbitrarily many copies we prove a sharp threshold for tests without second-sign feedback and a sufficient condition for tests allowing bounded menus of consistent feedback choices.

## Reproduction

1. Read [the proof](proof.md) and [the scope and source comparison](review.md).
2. From this directory run `python3 -I check.py` with Python 3.9 or newer and assertions enabled. It uses the standard library. Compare [the saved output](checks.txt). The tests illustrate finite instances.
3. Run `lake env lean Bounds.lean` with Lean 4.35.0 in a compatible Mathlib project with the file in its working directory. [Lean](Bounds.lean) checks auxiliary arithmetic only. The [local report](lean-report.txt) records the version and source digest.
4. Verify the nine recorded hashes with `shasum -a 256 -c SHA256SUMS`. [Research log](log.md) and [selected UTC technical record](trace.jsonl) document development and checks.

OpenAI Codex assisted with literature search, mathematical analysis, drafting, software and internal review. This written result awaits independent verification.
