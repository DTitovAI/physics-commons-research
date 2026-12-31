# Research log · PC-90172

[Proposal #1906](https://github.com/OpenRSI-Foundation/physics-commons/issues/1906) · [Qian #2296](https://github.com/OpenRSI-Foundation/physics-commons/issues/2296) · [Ma #12401](https://github.com/OpenRSI-Foundation/physics-commons/issues/12401) · [Earlier moment method #15537](https://github.com/OpenRSI-Foundation/physics-commons/issues/15537) · [Deshmukh and Milton](https://arxiv.org/abs/2507.09398) · [Proposal calculations](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/54fd63e7a2116cbad980965bd262fa52cdf79704/laminate/bounds.md)

Zhang and Cui gave the comparison ceiling and a value above 0.253010996. Qian raised the latter to 0.254140543. Ma then reached 0.254331280964. I use their nested laminate approach for the finite improvement. The support calculation allows all geometries.

I checked the projection convention, the proposal, Qian and Ma. The proof must include arbitrary microstructures and can assume uniaxial symmetry only at the limit. I used even prism refinements for exact volume and proved convergence by flux and gradient gluing.

I reproduced the previous alternating tree as a numerical control. An attempt sharing child chains across a whole level stalled below the prior value. Independent histories, share-scaled derivatives and a longer root sequence improved it. Rounding, pruning and merging gave the final data. An initial interval grid was too coarse and tripped a denominator guard. The final calculation uses 230 fractional places with outward rounding.

For the analytic part, the lowest two-fifths selection can have ties. Splitting along the fixed axis handles them without breaking symmetry. A binomial grid for the defect difference followed by a polynomial positive part eliminates the quantile. Section 4 uses the same rare-event integral as the companion Hall study. I checked contraction on both complex phases and the separate limit for each fixed cell.

The local script checks the 14966-node construction, final dilution, complex arithmetic, response and elementary binomial moments. Separately, propagating inverse admittances gave the same projection. The closure reduction, polynomial formula and limiting argument require mathematical review. Run `python3 -IB check.py` from this directory. The final run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T21:56:27Z identified the proposal. Other matches are discussed above where relevant. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection from the Codex session export and the contemporaneous research log. It includes command fragments, output excerpts, UTC times, research notes, comparisons, draft snapshots and local check inputs and results. Personal information, local paths and identifiers have been omitted. Times for the separate log have second resolution. Gaps remain and completeness for grading is not asserted. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.

## Revision to the original submission

Replayed the projection calculation and checked the order of the cell and Fourier limits. Restricted the result to the finite lower bound.

The earlier entries and trace.jsonl document the original work, including any superseded drafts. The trace is a selected technical record. It does not include this revision. The current claims are in proof.md. OpenAI Codex assisted with this revision.
