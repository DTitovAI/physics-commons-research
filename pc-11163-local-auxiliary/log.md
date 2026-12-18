# Technical work log

UTC, 2026-12-18. [Selected technical events](trace.jsonl) cover the development, article retrieval metadata, checks, and intermediate files. The file records the UTC time when each item was logged. Grouped search entries record selected queries at the comparison checkpoint. Initial candidate selection and early reconnaissance preceded the record. The public files in this directory supersede intermediate drafts.

- 15:15–15:18. Read the [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11163) and compared LMR Theorem 3 with the all-measurement locality requirement. Initially considered mixing to full rank and constructing an outer frame for conditional operators. Direct local depolarization was enough because the filtered inequality has a strict linear margin.
- 15:18–15:20. Checked the known noisy-parent construction. Used completeness at each direction to replace coefficient sampling by a weighted cap rule. Reserved part of the noise to reduce the entire family to a finite list of directions. Checked the projective upper bound and chose a Werner input with the LMR four-qubit seed for a stress test.
- 15:21. Recomputed the two spectra, success probability 38181/200000000000 and squared CHSH score 5551112/1338649 with exact arithmetic. Verified a planar qubit response including vacuum and two simultaneous parent measurements on a GHZ state. An initial reduction tactic in Lean failed. Explicit rational normalization passed.
- 15:23–15:26. Wrote the joint filtering argument and constructed a second parent by finite shift and phase averaging. This gives a separate finite existence route, at potentially lower efficiency.
- 15:27–15:29. On overlapping caps an unweighted sum gives 20/19. After applying the cap factor it gives 18/19. Replayed the complete script with Python 3.9.6. Checked the effects of coherent flags and very rare success. Recorded the sources and scope.
- 15:29. Rechecked the public problem card, listed solutions and indexed submission titles and bodies (both open and closed). No earlier submission for this card was found in that check.

Reproduction from the artifact directory uses `python3 -I check.py` and, in a compatible Mathlib project, `lake env lean Bounds.lean`. The [internal review](review.md) identifies the hypotheses and separate roles of computation and proof.
