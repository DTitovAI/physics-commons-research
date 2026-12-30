# PC-91461 · technical work log

30 December 2026 UTC · Denis Titov · assisted by OpenAI Codex

1. The original note reduces the switched process to a stationary determinant up to a positive finite ratio. After finding the supplemental answer, target the residual multiplicative factor. A fixed-window density estimate loses the quadratic correction when the window grows.
2. Recover the jump from dilation and concavity with the tilt present. Subtract its contribution inside the kernel before estimating large scales. Use weak tests on doubling scales and handle the inner logarithm by gap estimates.
3. Retain the second variation and the Barnes logarithm. Cancel the cutoff energy and check convergence of the remaining mixed terms. Finite determinant diagnostics use positive eigenvalues for the log determinant after an earlier floating point warning. At 8, 23 and 40 modes the incorrect sign fails the loop test.

## Direct comparison

[Proposal #14271](https://github.com/OpenRSI-Foundation/physics-commons/issues/14271) and [Zhang and Cui](https://github.com/DelicateNorman/half-filled-detection/blob/2b93282844d7513f79c44ef95c295713d97f2dd7/proof.pdf) give the stationary comparison and an O(log T) remainder. [Zhang and Cui’s supplement II](https://github.com/DelicateNorman/fermi-edge-power/blob/58d38b35aacfe5f3ea4f9e3cc1b67e116a5cbf0f/proof.md) already determines the requested limit with an o(log T) remainder after extracting that term. I use both works. The additional claim is convergence after normalization at the multiplicative scale.

Direct inputs in addition to I and II are the [uniform sine determinant estimate, Theorem 1.2](https://arxiv.org/pdf/1512.02883) and [Barnes asymptotics](https://dlmf.nist.gov/5.17#E5). Background checked at abstract level includes [post-selection](https://arxiv.org/abs/2310.00039), [waiting times](https://arxiv.org/abs/1408.6100) and [localized losses](https://arxiv.org/abs/2103.05671). Those three references are contextual.

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91461) and available open and closed submission titles and bodies were checked by problem identifier, proposal number, source name and topic. No separate solution issue for this card was found in the available search. The proposal materials are included in the comparison above. This is a limited search.

## Evidence

[trace.jsonl](trace.jsonl) is a partial, redacted technical selection. It includes source fingerprints, selected research notes, intermediate drafts, program inputs and execution records with UTC timestamps. Personal details and local paths have been redacted or excluded. The record is not a complete session export. Earlier trial scripts and preliminary statements can be superseded by the [proof](proof.md) and [final checks](check.py).
