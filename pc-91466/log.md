# Research log · PC-91466

[Proposal #13669](https://github.com/OpenRSI-Foundation/physics-commons/issues/13669) · [Background comparison in the catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91466)

The original question concerns pairwise resistance balls. A lower-volume estimate for intrinsic balls by itself is insufficient. I looked for a connected set with high resistance to all exits, which would certify an upper bound on the volume of the resistance ball.

I fixed a shortest path to a distant point and retained resistance to its fixed tail. Deleting path edges separates the branch count from selection. Positive association and truncation of the critical-cluster sizes then give a uniform lower probability even after a previous bounded exploration.

I localized the certificate by subadditivity of conductance and used a thin frontier instead of exposing the entire next exploration. Factorially spaced trials give a divergent sum of success bounds. The resistance error enters inside that sum with its small multiplier. Taking an arbitrarily small radius fraction at the end removes the remaining probability error.

This finite diagnostic enumerates 2,048 edge configurations and checks path cuts, wired conductances and deletion of unused edges with exact arithmetic. It also records failures of monotonicity for a moving intrinsic target. The probability estimates and the almost sure conclusion are analytic. Run `python3 -IB check.py` from this directory. The full run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T15:54:51Z found the proposal and no separate competing answer to this statement. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. It is not a complete session export. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.
