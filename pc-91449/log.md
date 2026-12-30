# PC-91449 · technical work log

30 December 2026 UTC · Denis Titov · assisted by OpenAI Codex

A direct perturbation at the critical pole leaves terms of order one. I considered a cut with only the past exact. The first unrestricted mode suggests an exponentially distributed amplitude. Controlling a bounded factor depending on the full configuration is then the main issue.

The initial idea of moving four fixed marks separately is too expensive. In every needed quartic term at least two positions are already summed. Aggregating these choices in the dissipation estimate reduces the cost to the square root of the relative displacement. The two fixed marks can then be averaged before applying a matching moment computation. Reversing the cut gives a separate consistency check on the bulk and boundary signs.

## Direct comparison

[Proposal #14122](https://github.com/OpenRSI-Foundation/physics-commons/issues/14122) by Xinglang Zhang and Zhiqing Cui establishes the comparison, critical bounds and normal family argument in [their accompanying analysis, §§2–7](https://github.com/DelicateNorman/slow-bond-return/blob/6f7334c61247bdbf09197b13521386069b4d1bb8/proof.pdf). I use those ingredients to identify the loss from exclusion and the common limit.

For current fluctuations see [Sharma et al.](https://arxiv.org/abs/2405.00654) and [Saha et al.](https://arxiv.org/abs/2605.26069). The argument uses no current large-deviation ansatz.

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91449) and available open and closed submission titles and bodies were checked by identifier, proposal number and topic. No separate solution issue for this card was found in that sample. The search is limited.

## Evidence

[trace.jsonl](trace.jsonl) is a partial redacted technical selection with UTC timestamps. It includes source comparisons, selected research notes, drafts, program inputs and execution records. Personal details and local paths have been excluded. This is not a complete session export. An intermediate draft tests a pointwise replacement that is too strong. The final proof only moves up to two fixed marks, summing the diffuse coordinates before the energy estimate.
