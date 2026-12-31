# Research log · PC-91440

[Proposal #14205](https://github.com/OpenRSI-Foundation/physics-commons/issues/14205) · [Zhang and Cui, pinned analysis](https://github.com/DelicateNorman/sampled-active-irreversibility/blob/5b014a985f5edaae74c0d16f7865587d4f9b3452/proof.pdf)

The log Jensen gap suggests Laplace variables and a symmetric integral kernel. Normalize the growing solution by its slope at the free end. The doubled grid is an immediate test of this representation.

Exploratory fits to the harmonic profile suggested that a one-sided energy bound could prove the sign. The first fit command lacked NumPy and was rerun with NumPy. Those fits are not used in the proof.

A dilation yields the large-spacing sign. The intermediate range uses a Gaussian convolution tail formula and a comparison principle. The final verifier uses narrower quadrature panels to simplify the remainder bound.

The driver brackets the Legendre data by rational arithmetic and runs the [finite comparison](enclose.cpp). The recorded run covers 2988 intervals from 19/64 to 6. Its explicit error bounds are part of the argument.

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T14:23:36Z found the proposal and no separate competing answer to this statement. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. It is not a complete session export. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.

## Revision to the original submission

Checked both updates under #14205 and their pinned sources. Replayed the comparison calculation. Recorded the priority of the all-interval statement and the overlap in the kernel and cut identity.

The earlier entries and trace.jsonl document the original work, including any superseded drafts. The trace is a selected technical record. It does not include this revision. The current claims are in proof.md. OpenAI Codex assisted with this revision.
