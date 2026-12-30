# PC-91454 · technical work log

30 December 2026 UTC · Denis Titov · assisted by OpenAI Codex

1. Starting from the positive diagonal kernel, separate early waiting times and the shape relative to the median. The leading shift from the early marks can be larger than the spacing. Retain the common minimum exactly.
2. Use the first gap as the density coordinate in the clipping comparison. Project the limiting logistic fluctuations off the translation direction. The curvature is 6. A square completion with an auxiliary positive parameter gives a scalar lower bound, with an error of order m⁻² near the potential minimum.
3. Recover the product from the projected covariance and compare the oscillator upper and lower bounds. Running python3 -B check.py gives 120 finite overlap checks, inverse variances 0, 4, 10, 18, 28, 40, 54 including the discarded constant mode, and a predicted scaled spacing 43.6593356057. The proof controls the actual limiting levels.

## Direct comparison

[Proposal #14234](https://github.com/OpenRSI-Foundation/physics-commons/issues/14234) and [Zhang and Cui](https://github.com/DelicateNorman/dicke-schmidt-gap/blob/4441a12f3198f10a6889d34dbb041d9b6cdcef5e/proof.pdf) give the leading level D and a counting law for a shrinking interval containing many levels. They propose the constant 4√3 D. I use their positive diagonal representation and obtain the actual individual spacings.

Background checked at abstract level includes [superradiant photonic states](https://arxiv.org/abs/1805.00712), [multimode Fock states](https://arxiv.org/abs/1910.03323), [Dicke radiation eigenmodes](https://arxiv.org/abs/2009.11687) and [a quantum soliton](https://arxiv.org/abs/1510.04311). The proof uses standard probability and spectral tools including partial-sum convergence, the representation theorem for weak convergence, the compact spectral theorem and the oscillator spectrum. These general textbook results are invoked without re-proving them.

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91454) and available open and closed submission titles and bodies were checked by problem identifier, proposal number, source name and topic. No earlier solution to this specific question was located there in the recorded comparisons. This is a limited search.

## Evidence

[trace.jsonl](trace.jsonl) is a partial, redacted technical selection. It includes source fingerprints, selected research notes, intermediate drafts, program inputs and execution records with UTC timestamps. Personal and environment details are excluded. The record is not a complete session export. Earlier trial scripts and preliminary statements can be superseded by the [proof](proof.md) and [final checks](check.py).
