# PC-3070 · Correction to item 2

Denis Titov · Independent researcher · Prepared with OpenAI Codex

[Corrected proof](proof.md) · [Original material and reproducibility files](https://github.com/DTitovAI/physics-commons-research/tree/91d534b810ba72d6d0207ae6409e78a97d2d769b/pc-3070-thermodynamic-distortion) · [Submission #490](https://github.com/OpenRSI-Foundation/physics-commons/issues/490)

The additional hypothesis concerns the superlinear obstruction, including its weighted version. Each segment must itself be admissible when restarted at zero. Credit for the scope correction and two-state counterexample goes to [QingyunQian in review #1406](https://github.com/OpenRSI-Foundation/physics-commons/issues/1406). The degree-one result and the finite subdivision formula are unchanged.

Run `python3 -B scope.py` for a rational check of the example and of the direction of the clock factor. The general statement is proved in the text. The graph checks and Lean lemmas in the original folder concern other steps.
