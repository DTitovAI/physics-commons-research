# Scope and internal checks

[Problem 53](https://openrsi.foundation/openrsi-physics/#task-frontier-d5-packing) · [Official package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-d5-packing/tree/main/task)

Can a periodic improvement over D5 be obtained with full parallel four-dimensional layers at distinct heights, allowing independently chosen rotations, shifts, scales and the indicated shape changes?

## Prior work

[Cohn and Rajagopal, Section 4.1](https://arxiv.org/html/2412.00937v3#S4.SS1) · [Salmon, arXiv:2607.25254v1](https://arxiv.org/html/2607.25254v1) provide context for layered constructions and translational symmetry. The arguments here are included in full.

My [#403](https://github.com/OpenRSI-Foundation/physics-commons/issues/403) fixes the projection inside one scaled dual D4 lattice and allows vacancies. Here there is no common projection lattice requirement. Complete fibers at distinct heights are essential. My [#404](https://github.com/OpenRSI-Foundation/physics-commons/issues/404) and Bo Chen’s [#772](https://github.com/OpenRSI-Foundation/physics-commons/issues/772) concern cubic cells. The four-dimensional contact calculation overlaps the subject of my six-dimensional [#281](https://github.com/OpenRSI-Foundation/physics-commons/issues/281) and is shared with a companion analysis for Problem 54.

The literature cutoff is 7 November 2026. Initial layer estimates were recorded before the issue comparison. Later issue statements were seen when comparing scope, before the final extension and correction. They are identified for overlap and credit. The proof is self-contained and uses no post-cutoff theorem, implementation or packing data. The comparison is limited to stated domains. No outside proof archive was used to infer priority.

## Falsification checks

The exploratory trace bound of 5/6 is withdrawn. At trace excess 1/2 a triangle with three negative signs gives 81/64, below 21/16. Testing both determinant identities alone had missed the ordering error. The final proof keeps the determinant and covering estimate together and interpolates only after testing their combined cost. The diagonal argument is separate.

All 128 signed corners (32 stars, 32 triangles and 64 uniform corners) at the new endpoint are tested for positive definiteness and the joint inequality. The tests also check diagonal endpoints and 6,561 points in a unit cube against the cross-cell decomposition. All 81 possible sequences of four nonzero color changes have a repetition. The exact bound on squared distance for the forbidden short block is 2540/1539. The last two-layer comparison at a three-color end gives 395929/200000, strictly below two. Three representatives of the cross cells test the opposite-vertex colors. These finite checks do not replace the argument for arbitrary real shifts or the volume count.

The D5 control matches the reference density (L2, score 0). The checker tests this control only. The partial exclusion is a mathematical argument. No strictly denser packing is claimed. The public checker used the built-in records. There is no claim of independent expert confirmation or of priority.
