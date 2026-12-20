# Technical work log for PC-90449

All times below are UTC on 2026-12-20. The [technical selection](trace.jsonl) gives source retrieval metadata, notes, technical file contents and test output. It omits some search actions, intermediate operations and outputs.

* 07:21–07:22. Read the public proposal and the three papers linked in the [comparison](review.md).
* 07:24–07:26. Tested the scope of the reversed-block construction. Its CP product realization is extra data, and the full-rank argument does not directly apply to a singular target. Changed the support test to a necessary range constraint. For the finite-copy question looked for two separable endpoints allowing a relative comparison of insertions.
* 07:28. Matched the planar orbit weights with two endpoints of the Lei et al. family. Paired insertion terms by their cardinality. The copy ratio for 1/7 was about 6.63106. Reduced the one-copy endpoint to an independent right-kernel estimate. Tested the reversal obstruction via commuting triple products of Kraus coefficient matrices.
* 07:32–07:35. Wrote the proof and ran the command below. Rational intervals prove the floor is six. Removing reflections fails the full-matrix check. The scalar relaxation is sharp in the small downset tests and has an explicit sharp example for every n. The obstruction uses symmetric support, which is stronger than invariance of the operator under swap.

~~~sh
python3 -B check.py
~~~

[Output](checks.txt). The all-copy question for the fixed example remains open.
