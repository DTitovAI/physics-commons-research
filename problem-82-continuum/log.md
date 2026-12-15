# Development and checks

The starting point is the finite-count argument in [1031](https://github.com/OpenRSI-Foundation/physics-commons/issues/1031). This record covers the continuum extension. All recorded times are UTC.

1. Separate the single-plus constraints from the normalization of the full table. The original construction paid for individual rows, columns or pairs and its bound on the retained mass grew with the setting count.
2. Factor an inner mismatch after clipping the ratio vector. A first version clipped two coordinates independently. Radial clipping gives a shorter simultaneous representation using a circle integral. The column cost of that block must be subtracted in the reverse orientation too.
3. A provisional outer construction used spherical responses on dyadic layers. A further split into a scalar radial square and a positive angular term permits two one-dimensional derivative integrals and a single global circle block. The angular charge of either input stays linear in its own ratio.
4. Duplicate the two oriented groups with the opposite click status complemented. This makes the final two outer residual charges independent of the remote setting. Bound the total length of the resulting submeasure before drawing the erasure flags.
5. Check the constants by exact fractions, including the small first-layer slack. For larger amplitude ratios use direct expansions of all four double clicks. Check the scalar lemmas in Lean. Resolve missing imports and clear three positive denominators explicitly. Compare a separate finite-block implementation against contractions with the two-qubit state. The implementation partitions the circle, the threshold triangles and the radial intervals at all response changes. It uses floating-point arithmetic and checks each of the nine entries after completing the erasures.
6. Compare the statement with the public problem, earlier submissions and related detector models. The restricted theorem and its proof are offered for mathematical review.

[Selected actions](actions.jsonl) records technical constructions, evidence, source comparisons and file edits in normalized form. [Replay](replay.py) rebuilds the recorded files and checks hashes. The numerical comparisons and the Lean lemmas have narrower scope than the written proof.
