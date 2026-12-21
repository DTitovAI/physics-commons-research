# Development · 21 December 2026 UTC

1. Compared the problem, #828 and #2346 with the new target of a bounded additive loss. A single threshold and a global error budget as in #2346 would still incur a growing loss in that estimate.
2. Moved to adjacent lower thresholds for underfull events. Conditional count bounds for a single ray and a pair of coordinates allow both the fallback and a local correction budget. Used the weighted product inequality from #2346 also in the lower-tail direction.
3. A direct correction of uncentered errors risks a factor proportional to the threshold. Corrected scalar expectations before judging matrix errors in the conditional standard-deviation norm. Discarded poorly separated pairs and solved a weighted graph equation twice. The second inversion accounts explicitly for the different local norms.
4. Checked the constants with rational arithmetic and tested the conditional variance and graph inversion numerically. The final simultaneous-hit correction is existential by compact convex separation. No large-dimensional sampling experiment is needed.
5. The official PC-001742 verifier was run on the package directory, then on the final submission subdirectory. Both reported a missing Lean solution. The scoped formal target is the full equality. The written bound does not establish that claim.

The accompanying record contains selected technical events, some recorded after the calculations, source comparisons, file snapshots and reproduction output. It excludes earlier sessions, some searches, exploratory computations, intermediate edits and other unselected events. Its times refer to recording in UTC. This is a partial record.
