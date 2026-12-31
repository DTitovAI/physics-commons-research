# PC-91653 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Whole problem

No earlier solution submission located. [#16470](https://github.com/OpenRSI-Foundation/physics-commons/issues/16470) is the proposal. Tebyanian and Sun obtain a strict gap separately at each length by Theorem S2 and explicitly ask about uniformity.

## Development

The proof of exact impossibility in Proposition S3 singles out a first nonscalar effect. For an approximate result, a weak first effect can be refined. A fixed threshold on the accumulated effect and a first crossing avoid summing losses over the length. The rightmost tie rule uses only simultaneous outputs to the right and at the chosen site. At that point the predecessor still has two plausible values. Convexity preserves a wrong-axis cost through later refinement. Pairing identical suffix strings in the posterior converts that cost to a parity loss even with the prefix given to the decoder.

## Verification and scope

The script checks 15 finite adaptive protocols by exact arithmetic, with 19,788 terminal records, 59,004 local parity comparisons, simultaneous crossings and further measurements after a crossing. The proof for arbitrary depth and outcome sets is analytic.

The proof uses the rightmost site at the first threshold crossing, a martingale under conditioning on the preceding label, and an overlap bound for the remaining parity. The constant is a uniform bound. Its optimality is open. Expert review requested. There is no checking program on the card.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 with the standard library, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. The proof and final successful run take precedence over earlier versions. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
