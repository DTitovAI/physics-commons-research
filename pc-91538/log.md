# Research log · PC-91538

[Proposal #15279](https://github.com/OpenRSI-Foundation/physics-commons/issues/15279) · [Jokela et al., Eqs. (2.33) and (2.34)](https://arxiv.org/abs/2505.14397)

The proposal asks for the two-fixed-point Einstein case of the inequality in Eq. (2.34) of Jokela et al. Their numerical examples motivate the question. The argument here compares dilations of arbitrary least caps and allows changes of minimizing branch. I found no previous solution submission to this question in the records searched.

Begin with the desired upper bound on a second derivative. Use a smooth family of competitors touching the minimum from above, so no minimizing branch has to be differentiated through a switch. First reduce the global minimization by slicing, then use the inverse cap equation at the axis.

The sign comes from the bound on the product of the radius, its slope and the logarithmic derivative of the wall. Integrating by parts leaves a moving lower endpoint and a tip term. Track the change in anchor radius at the same cutoff. The first quadrature in log depth failed the tolerance near the tip. Using the square root of the log depth ratio resolved the endpoint and passed the same comparison.

Check the UV normalization independently of any interchange of derivatives with the scaling limit. Subtract the divergent radius modes, use the sign of the singular curvature at changes of minimizer and test the scaled distribution against positive functions. Compare with truncating caps already anchored at the conformal boundary.

The local comparison tests the second-variation identity in 24 integrations with five dilations each. The radius-weighted discrepancies were below 0.00001. The pure AdS check at cutoff-to-tip ratio 0.01 gave 0.125096567 in units with limiting value 1/8. These diagnostics test the calculation, while the proof is analytic. Run `python3 -IB check.py` from this directory. The final run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T20:53:13Z identified the proposal. Other matches are discussed above where relevant. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection from the Codex session export and the contemporaneous research log. It includes command fragments, output excerpts, UTC times, research notes, comparisons, draft snapshots and local check inputs and results. Personal information, local paths and identifiers have been omitted. Times for the separate log have second resolution. Gaps remain and completeness for grading is not asserted. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.

## Revision to the original submission

Checked the Jacobi equation, the sign in the change of variable, the regular reparametrization and the difference of the two momentum limits. Added the argument of [u9lyfish’s regularity argument, part 2 of the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15532#issuecomment-8235617013) to §4. Repeated the original diagnostic computation.

The earlier entries and trace.jsonl document the original work, including any superseded drafts. The trace is a selected technical record. It does not include this revision. The current claims are in proof.md. OpenAI Codex assisted with this revision.
