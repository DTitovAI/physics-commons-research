# Work log · PC-91226

28 December 2026. All times below are UTC. Selected development events are in [trace.jsonl](trace.jsonl), including intermediate proof files. The current [proof](proof.md) supersedes those versions.

- 11:39–11:41. Screened the public catalogue, contribution index and submission titles and bodies. Read the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-091226/) and [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10973). Searched for prior work on polyelectrolyte stretching and relative entropy transfer. Used [Dignon et al.](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1005941) for physical background. The mathematical construction uses the precise interaction on the card.
- 11:41–11:43. Tested stretching for a chain of positive charges. A fixed-end conditional estimate fails when the segment is taut. Switched to insertion at fixed outer beads. To retain control of spatial returns while using long intervals to control alignment, kept the exact tangent remainder.
- 11:47–11:50. Fixed the cube side and displacement margins. Wrote the first proof with shifted inverse screening N^(-2). The five free caps in the training comparison improve the probability estimate from O(h^(-5)) to O(h^(-10)).
- 11:51–11:52. Tested the endpoint loophole. Ignoring the shortened bond leaves the center at offset +3. Recorded the explicit projection and length estimates.
- 11:52–11:55. A refreshed comparison found [#12061](https://github.com/OpenRSI-Foundation/physics-commons/issues/12061). Read the [pinned proof](https://github.com/fykuang02/open-problem/blob/ab5c25351f8f4d97af1f21917dd065fb5c3bc6e1/problems/PC-91226/README.md), which identifies the flat-well case as remaining. Retained that distinction. Replaced the unscreened approximation by the tangent of the screened potential and matched the covariance row sum to the effective interaction range. Added the bulk limit for fixed windows.
- 11:56–11:58. Rechecked slow descreening, core constraints and the dependent residual sum. Ran the two commands below. The output includes 16,384 exact rod identities, 1,098 interval counts, the 64-state residual test and 900 screening checks. See [review.md](review.md).

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

[Outputs](checks.txt). These technical records include source metadata, selected research updates, manuscript revisions and test events. They omit some searches, commands, intermediate outputs and edits. Local paths and environment identifiers are excluded.
