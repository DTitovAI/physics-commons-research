# PC-91501 · technical work log

30 December 2026 UTC · Denis Titov · assisted by OpenAI Codex

After centering the oscillators, I looked for a way to bound the physical ground energy without estimating a Schur complement near the last retained shell. The initial idea was to test a polynomial pointwise. Instead, I propagated its overlap with a positive eigenfunctional beginning with the constant one. A bound on the accumulation of local errors suffices when the unknown top eigenvalue is on the adverse side of the proposed threshold.

The pilot calculations used degrees 11, 13 and 15. The comparison at degree 13 motivated tightening the tail at 15. An early check of the final subtraction omitted the 9/2 energy shift in an assertion. That run exited unsuccessfully. The corrected program uses the shift and passed on a new run. The small degree-3 calculation checks all 11,550 coefficients through their degree sums and maxima at steps 0 to 11. It does not duplicate the full degree-15 computation.

## Direct comparison

[Proposal #14670](https://github.com/OpenRSI-Foundation/physics-commons/issues/14670) by Mr Jordan reports a gap interval of [0.696554910225, 0.858393518733]t. I use the scalar minimization in the [separable calculation](https://github.com/jjoshua2/open-problems/blob/8ebcb0602e03800b897e6392e9332a9a67b32c76/research/certified-Holstein-P6-AP8-exact-separable-scalar-minimum/RESULT.md) and enclose it again. The new part is a two-sided physical ground-energy certificate controlling the full oscillator tail. The [earlier bulk question](https://github.com/OpenRSI-Foundation/physics-commons/issues/13797) concerns a different target.

The [prior upper certificate](https://github.com/jjoshua2/open-problems/blob/57ab9eebc51c8898a4545dfe847f16eded7d5124/research/certified-Holstein-AP8-centered-rank-variational-upper/independent/README.md) and [prior lower certificate](https://github.com/jjoshua2/open-problems/tree/f4b00711a5afd567aed3d9b4b681e532dc3f8906/research/certified-Holstein-AP8-relative-M6-rank78-lower) give the previous physical interval in §1. A [test with the next exterior rank](https://github.com/jjoshua2/open-problems/tree/ed01d69d9b580a8f9651538345e34035de898c53/research/Holstein-AP8-relative-M6-rank789-nonwin) documents a limitation of that approach. The proposal discloses the same quantitative question as P-0196 at Left to Solve. No cross-venue priority claim is intended. Background on the model is available in [optical response](https://arxiv.org/abs/cond-mat/9803245) and [phase diagram](https://arxiv.org/abs/cond-mat/9802215), and on the [energy witness](https://arxiv.org/abs/quant-ph/0408086).

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91501) and available open and closed submission titles and bodies were checked by identifier, proposal number and topic. No separate solution issue for this card was found in that sample. The search is limited.

## Evidence

[trace.jsonl](trace.jsonl) is a partial redacted technical selection with UTC timestamps. It includes source comparisons, selected research notes, drafts, program inputs and execution records. Personal details and local paths have been excluded. This is not a complete session export. The earlier degree-11, 13 and 15 pilot files are identified by their filesystem modification times converted to UTC. The pilot named iterate.cpp is superseded by the final program of that name. The failed assertion and the corrected execution are both included.
