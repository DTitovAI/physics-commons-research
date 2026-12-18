# Technical work log

UTC, 2026-12-18. [Selected technical events](trace.jsonl) cover the development, article retrieval metadata, checks, and intermediate files. The file records the UTC time when each item was logged. Grouped search entries record selected queries at the comparison checkpoint. Initial candidate selection and early reconnaissance preceded the record. The public files in this directory supersede intermediate drafts.

- 15:15–15:18. Read the [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8720) and checked the quantum question, Eq. (94) in the review and Cao–Peng. Began with one repeated CHSH block per rectangle. The four-cell obstruction concerns whole words at fixed inputs. Kept the raw erasure events in the functional.
- 15:18–15:19. Derived the weights for three constant flag probabilities. Replaced the single failed-cell charge by a rectangle incidence bound of four. Reused blocks by binary labels and then by fixed separating functions.
- 15:19–15:20. Wrote and ran the exact check script. Four local strategies can arrange losses on separate cells. A weak acceptance cutoff would give a false conclusion. With strict acceptance all 90,788 finite tables tested satisfy the bound. The first Lean run lacked a tactic. A direct polynomial calculation then passed.
- 15:24–15:25. Wrote the graph extension. Compared edge-component joins with cycle detection for all 32,768 graph/mask choices at three settings per side. Exactly 952 of those choices contain a live cycle. Verified the single-cycle formula by a separate construction.
- 15:26–15:28. Compared related literature. Replayed the script with Python 3.9.6 and checked six strict-gap examples. Added the concentration estimate in the proof and audited the role of dimension, alphabet, and unconditional scoring.
- 15:29. Rechecked the public problem card, listed solutions and indexed submission titles and bodies (both open and closed). No earlier submission for this card was found in that check.

Reproduction from the artifact directory uses `python3 -I check.py` and, in a compatible Mathlib project, `lake env lean Bounds.lean`. The [internal review](review.md) identifies the hypotheses and separate roles of computation and proof.
