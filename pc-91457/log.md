# PC-91457 · technical work log

30 December 2026 UTC · Denis Titov · assisted by OpenAI Codex

1. Subtract the matched trajectory before changing to reciprocal time. Determine which complex first harmonics can be generated using a positive periodic rate, and keep the work identity for a difference state.
2. Removing the sign constraint leads to a quadratic cost supported on only one frequency half-line. A branch continuation and a separate finite projection argument both make the free gain unbounded. Exact rational checks confirm the latter calculation for up to 20 probes.
3. Return to the sign constraint. An oscillating field stores and returns work. Four successive cancellations remove the oscillatory power through the required order. The final comparison in absorption norm allows the auxiliary seed to tend to zero after the other limits.

## Direct comparison

[Proposal #14253](https://github.com/OpenRSI-Foundation/physics-commons/issues/14253) and [Zhang and Cui](https://github.com/DelicateNorman/tunable-point-trap/blob/7bde517ee1bb019d93c04a6cb9f536e8f52644ee/proof.pdf) give a gain of at least 0.02257/d and an upper bound of order (log d)/d above one quarter. I use their matched solution and reciprocal time coordinate. The new construction makes the first-order gain exceed any fixed constant for all sufficiently large distances.

For the fixed detector see [Krapivsky, Luck and Mallick](https://arxiv.org/abs/1311.6298), cited as background. The proof uses [the fixed-order Bessel asymptotics](https://dlmf.nist.gov/10.17) at infinity and derives the uniform estimate separately in §3.

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91457) and available open and closed submission titles and bodies were checked by problem identifier, proposal number, source name and topic. No separate solution issue for this card was found in the available search. The proposal materials are included in the comparison above. This is a limited search.

## Evidence

[trace.jsonl](trace.jsonl) is a partial, redacted technical selection. It includes source fingerprints, selected research notes, intermediate drafts, program inputs and execution records with UTC timestamps. Personal details and local paths have been redacted or excluded. The record is not a complete session export. Earlier trial scripts and preliminary statements can be superseded by the [proof](proof.md) and [final checks](check.py).
