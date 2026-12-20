# Work log · 20 December 2026 · UTC

This record covers technical milestones. The [selected record](trace.jsonl) contains retrieval metadata, timestamped technical notes, revisions and check outputs. A local path is masked in the failed compatibility test. The times on notes record when the notes were written. Some searches, exploratory tests, edits and intermediate output are omitted. The current files supersede earlier versions.

* Read the open question, Watanabe's paper, the prior proof in #2077 and the K3,4 argument. Compared the reach of degree reductions. A zero-field elimination adjacent to two large-degree neighbors with parallel bonds does not close the general rank-five case by the argument tried here.
* Examined a three-spin route, including an exploratory NumPy scan, and the distinction between nonnegative and mixed real fields. No three-spin estimate is assumed in the result.
* Switched to a connected background plus small extra labels. The first test used one moved edge linking two copies. A comparison to the full graph requires tracking which terms can be much larger than that edge. Retaining all globally fixed labels removes this difficulty.
* Expanded the selected partition function about the simple first zero of one background copy. Only matchings survive at square-root scale. Compared a single permutation cycle against intersecting moved cycles using a star with one additional edge. This changes a sufficient strict inequality into a degree-by-degree extremal formula.
* Rechecked the determinant sign, uniform error, double arcs and disconnected equality. Replaced an unsupported integer population-count method with a portable equivalent and reran the exact tests. See [scope and checks](review.md).

OpenAI Codex assisted with search, proofs, writing and computation. Text extraction used pypdf. The reproduction script uses Python's standard library. No official program or external mathematical validation is claimed.
