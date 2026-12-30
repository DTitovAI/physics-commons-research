# PC-91476 · technical work log

30 December 2026 UTC · Denis Titov · assisted by OpenAI Codex

1. Work back from the exact-moment scale 4Ml in the proposal. Match the analytic continuation costs by using the phase of an elliptic integral for both inequalities.
2. Check the jump formula independently. At the endpoint frequency the proposed diagnostic envelope with prefactor 11 at the full strip width already fails for the second coefficient. The proof uses a strictly interior shift, which suffices when the polynomial degrees differ by a fixed small fraction.
3. The nonlinear coordinate changes the odd space. First truncate at twice the count and estimate the odd coefficients of a bounded sum. Absorb the higher-order remainder, then vary the count on both sides of n. Only the reconstruction of the original measurements requires a separation estimate.

## Direct comparison

[Proposal #14362](https://github.com/OpenRSI-Foundation/physics-commons/issues/14362) and [Zhang and Cui](https://github.com/DelicateNorman/rheology-prediction-horizon/blob/c37691ab2410919d103529bd4188c32624000c64/proof.md) give the cubic time scale and bound the curve between two time rescalings, log(3+2√2)/8 and 10. I use their limit for exact moments and give a proof of that input in §6. The new step is to match the measurement costs on both sides, including the effect of the sparse loss data after a nonlinear change of variable.

For context on analytic continuation with Stieltjes data see [Grabovsky](https://arxiv.org/abs/2101.02775) and [Brown and Grabovsky](https://arxiv.org/abs/2401.15178). These abstract-level comparisons are background. The exact-moment input is from the proposal note.

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91476) and available open and closed submission titles and bodies were checked by problem identifier, proposal number, source name and topic. No separate solution issue for this card was found in the available search. The proposal materials are included in the comparison above. This is a limited search.

## Evidence

[trace.jsonl](trace.jsonl) is a partial, redacted technical selection. It includes source fingerprints, selected research notes, intermediate drafts, program inputs and execution records with UTC timestamps. Personal details and local paths have been redacted or excluded. The record is not a complete session export. Earlier trial scripts and preliminary statements can be superseded by the [proof](proof.md) and [final checks](check.py).
