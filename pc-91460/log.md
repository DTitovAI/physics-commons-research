# PC-91460 · technical work log

30 December 2026 UTC · Denis Titov · assisted by OpenAI Codex

1. Retain the separated reference spectrum and opposite-parity norm comparisons in §§2–4 of the proposal note. Try moving only one class and control partial sums instead of the worst independent displacement. This gives a single logarithm by a trace norm estimate.
2. Separate the linear term from the quadratic error. Independently round the prefixes and take a dyadic maximum over all observation sites. The second stage initially lacks the first stage’s reference eigenvectors. Compare the two evaluation maps by Cauchy denominators, column factors and row normalization.
3. Check the signed norm formula and the central edge independently. In the low band use bounded recurrence products, including for the uniform-in-tolerance lower edge scale. The outstanding difficulty is cancellation of higher variations over low frequencies.

## Direct comparison

[Proposal #14268](https://github.com/OpenRSI-Foundation/physics-commons/issues/14268) and [Zhang and Cui](https://github.com/DelicateNorman/spring-pulse-transfer/blob/a2d6df37a06106d96876ece92f2498ca69efef0b/proof.pdf) give the inverse weights, separated reference spectrum and projection method for an O_δ(n log² n) bound. I keep the reference chain and replace individual rounding by independent rounding of cumulative sums in two reflection classes.

Background read at abstract level includes [Vaia on perfect transmission](https://arxiv.org/abs/2008.01685), [quasiuniform chains](https://arxiv.org/abs/1804.07489), [spin mirrors](https://arxiv.org/abs/quant-ph/0501007) and [spectral surgery](https://arxiv.org/abs/2412.02321). The proof uses the exact transfer condition and derives it in §2. High fidelity alone would not meet the target.

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91460) and available open and closed submission titles and bodies were checked by problem identifier, proposal number, source name and topic. No earlier solution to this specific question was located there in the recorded comparisons. This is a limited search.

## Evidence

[trace.jsonl](trace.jsonl) is a partial, redacted technical selection. It includes source fingerprints, selected research notes, intermediate drafts, program inputs and execution records with UTC timestamps. Personal and environment details are excluded. The record is not a complete session export. Earlier trial scripts and preliminary statements can be superseded by the [proof](proof.md) and [final checks](check.py).
