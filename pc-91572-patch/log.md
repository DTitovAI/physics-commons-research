# Work log · PC-91572

1. Compared the statement in [#15738](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738) with [#15854](https://github.com/OpenRSI-Foundation/physics-commons/issues/15854) and [#15861](https://github.com/OpenRSI-Foundation/physics-commons/issues/15861). Kept the two spans and lower-corner sign of each path-tree walk before summing over placements.
2. Improved the norm estimate by charging edges according to the last run of turns. Bounded the signed coefficients using rectangles of suitable parity.
3. Compared word sums with a separate integer matching recursion. Corrected an unintended floating point conversion for negative coordinates, reran the check and enclosed the signs with rational errors.
4. Checked clipping and the orientation difference separately to avoid an unjustified claim of uniform absolute error in elongated boxes.

OpenAI Codex assisted with research, derivation, writing and checks. The [UTC record](trace.jsonl) combines technical excerpts from the Codex session export with contemporaneous notes, scripts, outputs and proof drafts. It is an incomplete selection. Local identifiers and private details were removed. Use the [final proof](proof.md) and [reproduction instructions](README.md) for review.
