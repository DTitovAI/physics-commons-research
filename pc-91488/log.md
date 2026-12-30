# PC-91488 · technical work log

30 December 2026 UTC · Denis Titov · assisted by OpenAI Codex

The starting point was to sum the expected hitting-time increments over all positions. This makes their quadratic cost accessible by stationary occupancy. I then tried returning to one internal word to get paths that can be permuted.

An early single-fiber comparison in the notes was insufficient. Paths can leave a fiber internally even if their endpoints return to it. Projecting onto every parallel fiber cancels the other block exactly, but a short orbit can still cancel the whole variation. For each word, only one transverse location can have a greater than one-half probability of finishing at zero. Many disjoint first-crossing bands away from those exceptional positions control the relative weight of every distant endpoint. This supplies the needed long orbit even when escapes are rare.

## Direct comparison

[Proposal #14413](https://github.com/OpenRSI-Foundation/physics-commons/issues/14413) by Xinglang Zhang and Zhiqing Cui gives an exponential upper bound in the [background construction](https://github.com/DelicateNorman/memory-limited-search/blob/b75ae2106d3a3c28590381cf7a4d5e652d096475/proof.pdf). The argument here is independent of that construction and gives the requested lower bound.

[Short-memory search](https://arxiv.org/abs/2105.10207) and the [review](https://arxiv.org/abs/2311.05403) give context for the model.

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91488) and available open and closed submission titles and bodies were checked by identifier, proposal number and topic. No separate solution issue for this card was found in that sample. The search is limited.

## Evidence

[trace.jsonl](trace.jsonl) is a partial redacted technical selection with UTC timestamps. It includes source comparisons, selected research notes, drafts, program inputs and execution records. Personal details and local paths have been excluded. This is not a complete session export. The exploratory entries precede the correction of the single-fiber argument. The proof uses all fibers and the long orbit bound.
