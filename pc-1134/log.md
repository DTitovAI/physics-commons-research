# Research and verification log

30 December 2026, UTC. Times below refer to the recorded work events.

* 12:03. Screened the public problem data and available solution titles and bodies. The end-reservoir clause permits a mechanical existence example. The registered program is restricted to a particular pinned quartic system.
* 12:06–12:10. Compared #10788 and #10905, the related #11170 and the Misaki paper. Tested a strip mechanism using two active actions. Derived the period drop, the neighboring-walk strategy for a sharp equilibrium cutoff and the two-index test of local Gibbs convergence.
* 12:11. **Rejected the first draft.** Checking only the symplectic form at fixed pair energy missed a mixed term. The early drafts in the technical selection are superseded. A further possible approach using dyadic gates would require extra control of singular stationary limits. No result here depends on that approach.
* 12:12–12:15. Used a distinct local timing rotor and a compensating common-angle shear. Derived (8)–(11) for heterogeneous samples. The apparent reverse-row sign obstruction in (12) reduced to a sum of products of three different widths.
* 12:16. Ran `python3 -IB check.py` from the material directory. [Exact results](check.txt) cover 1,360 strip lists, 80 stationary first-moment systems, 30 exact ring sums and four second-moment examples. Rechecked available open and closed submission bodies and the published card.
* Checked the finite-ring answer separately by the corrected current martingale in [audit.md](audit.md).
* Ran `python3 -I -B work/official/tasks/PC-001134/tests/verifier/check.py pack/pc-1134` with the official verifier from the [task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-001134). It reported `{"valid": false, "level": null, "milestone": null, "score": null, "message": "missing pack/pc-1134/Solution.lean"}`. This is a non-pass. The written theorem concerns an alternative collision model and the explicit reservoir route of the public question.

[trace.jsonl](trace.jsonl) is a partial technical selection with timestamps, draft stages, failures, source records, program text and results. Some exploration, intermediate edits, retrievals and console outputs are omitted. The proof and audit give the final argument.

## Additional scope check, 30 December 2026 (UTC)

Rechecked the written question, the two alternative routes and related work. The homogeneous value 1/6 is already available in the earlier construction with equal strips. Added the nonmixing example, a separate propagation of current covariance and direct checks of 1,296 finite systems, including 1,200 with unequal exchange probabilities. The finite computations test identities. The sharp-cutoff limit is a written argument in §§4–5. See [heterogeneous case](heterogeneous.md) and [output](heterogeneity.txt).

The appended records from 12:39 to 12:44 include the revised files and local runs. Earlier drafts and directory names above are historical. The current [reproduction instructions](README.md) and [registered verifier output](check_output.txt) supersede them. Repeated the checker command with pack-checked/pc-1134 as its argument. The registered formal target still has no Solution.lean in these materials. The additional record is selective and excludes exploratory steps. Local file paths are omitted.

At 12:48 UTC added the full equal-strip finite-current identity with the previous two-reservoir result. Its algebra is shown in the supplement.

## Revision to the original submission

Read the two-reservoir theorem (c) in the fixed source for #10905 and compared its estimate with (13). Repeated check.py and heterogeneity.py. Updated §7 and the model scope.

The earlier entries and trace.jsonl document the original work, including any superseded drafts. The trace is a selected technical record. It does not include this revision. The current claims are in proof.md. OpenAI Codex assisted with this revision.
