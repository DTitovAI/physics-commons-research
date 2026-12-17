# Development and internal review

17 December 2026, UTC. OpenAI Codex assisted with search, mathematics, tests and writing.

1. Compared the question to the nonsemialgebraic projection in Csirmaz and to the older symmetrized section. A projection can discard active constraints. I inverted the fourteen nonnegative coordinates at the exceptional ray, checked the rank columns and matched them to the published Ingleton decomposition. The companion PC-4429 uses the same table to control dual decompositions.
2. For an exact plane, I fixed all uncharged coordinates and filled the residuals with entropic columns. This adapts the correction idea used in my PC-1742. A shared bit gives a negative direction to verify the interior condition. Projective normalization retains straight segments.
3. The initial scalar comparison used a square-root logarithmic gap. I found the stronger scalar bounds of Mergen and rederived the lower estimate using his center packing, averaging one lattice translate and using a binary word with variable color degrees. I checked how the degrees cancel and why all four charged coordinates can be filled simultaneously. I credit the scalar rates to prior work.
4. I tested the attempted inference from a nonsemialgebraic germ to a segment-free arc by constructing a polygon through dyadic points. That inference fails. The Baire argument instead varies both base point and direction to force full facets under a negative answer.
5. Tests included a malformed support with an extra color in a neighborhood intersection, a finite 20-point cap, explicit projective inverses and more than fifteen thousand shell identities. Lean checked auxiliary algebra. The [official intake](check_output.txt) reports missing `Solution.lean`. The full segment-free statement is open in this work.

[Trace](trace.jsonl) is a selected record of technical actions, with source identifiers, mathematical checkpoints, file development, tests and selected outputs. Times in UTC refer to recording or completion. Some recaps and source indices are retrospective. Personal paths are removed where marked.
