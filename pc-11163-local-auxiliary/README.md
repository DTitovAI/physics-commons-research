# PC-11163 · A Bell-local auxiliary for arbitrary entangled inputs

Denis Titov · Independent researcher

**Proposed full solution of the [stated single-copy problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11163).** A seeded CHSH violation survives weak depolarization. Orthogonal erasures then give a common finite model of every ordinary local POVM experiment. Pulling back preprocessing proves the auxiliary-only CHSH requirement. The joint experiment declares success before the settings.

For the shortest route read Sections 1–3 of the [proof](proof.md), using the finite twirl at efficiency $d/J$ in place of the sharper cap construction. Section 4 compares efficiencies, and Section 5 checks a concrete input. The success probability can be small. The statement has no requirement to return a catalyst.

## Files and reproduction

1. Read [the written argument](proof.md) and [the literature comparison and internal review](review.md).
2. From this directory run `python3 -I check.py` with Python 3.9 or later, standard library only, assertions enabled. Compare [the output](checks.txt). Computations are checks of finite instances.
3. In a compatible Mathlib project with Lean 4.35.0, put [Bounds.lean](Bounds.lean) in the working directory and run `lake env lean Bounds.lean`. The [report](lean-report.txt) covers the stated arithmetic lemmas only.
4. Check the other nine files with `shasum -a 256 -c SHA256SUMS`. [Work log](log.md) and [selected technical events](trace.jsonl) give the development record.

OpenAI Codex assisted with research, derivation, drafting, implementation and internal checks. The full written argument is submitted for independent verification.
