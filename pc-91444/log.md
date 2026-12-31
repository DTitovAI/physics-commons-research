# PC-91444 · technical work log

30 December 2026 UTC · Denis Titov · assisted by OpenAI Codex

1. Compare det(I−Q) with two Dirichlet intervals. Subtract the pole of the inverse multiplier and localize the remaining matrix at two cores and a junction. A direct bound on the number of exceptional eigenvalues would still allow logarithmic errors.
2. Use the positive comparison of the proposal at the junction. Cutoffs and the positive harmonic equation yield two bounded modes in total. Their two endpoint differences are independent. Test the sign convention by reconstructing the image projectors. This caught reversed exterior signs in the initial diagnostic.
3. Check a second calculation of the overlap by eliminating the odd sites. The first exterior quadrature double-counted index 32 and failed a direct comparison. Start the block at 33 and test it against a direct compression. Running python3 -B check.py then gives 0.27614728 and 0.27614750 in the larger diagnostic at d=512 and 514. Earlier figures in the record are superseded. A warning audit replaced the direct hyperbolic square by a decaying exponential expression and compared the log determinant from symmetric eigenvalues with Cholesky factors. Both give the same displayed output.

## Direct comparison

[Proposal #14215](https://github.com/OpenRSI-Foundation/physics-commons/issues/14215) and [Zhang and Cui](https://github.com/DelicateNorman/vacancy-overlap/blob/1f115607a236a41abcb1bd60d3df3d414ca5122c/proof.pdf) give the logarithmic exponent and the largest excitation asymptotic. I use their sign transform and positive comparison, reproduced in §1, and evaluate the order of the singular determinant correction including its nonzero prefactor.

The [eta transformation](https://dlmf.nist.gov/23.18#E5) gives the interval product. Background abstracts inspected include [Hankel determinants](https://arxiv.org/abs/1808.08009) and [the orthogonality exponent](https://arxiv.org/abs/1407.2512). General facts about Fourier transforms, Fredholm determinants and compact operators are used as standard tools. The proposal-number search also matched unrelated citations to arXiv:2209.14215, excluded by their titles and texts.

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91444) and available open and closed submission titles and bodies were checked by problem identifier, proposal number, source name and topic. No earlier solution to this specific question was located there in the recorded comparisons. This is a limited search.

## Evidence

[trace.jsonl](trace.jsonl) is a partial, redacted technical selection. It includes source fingerprints, selected research notes, intermediate drafts, program inputs and execution records with UTC timestamps. Personal and environment details are excluded. The record is not a complete session export. Earlier trial scripts and preliminary statements can be superseded by the [proof](proof.md) and [final checks](check.py).

## Revision to the original submission

Read the 29 December announcement and the fixed prefactor proof. Compared the junction steps and replayed the finite determinant diagnostics. Updated priority for the limiting statement.

The earlier entries and trace.jsonl document the original work, including any superseded drafts. The trace is a selected technical record. It does not include this revision. The current claims are in proof.md. OpenAI Codex assisted with this revision.
