# Research log · PC-91062

[Proposal #9414](https://github.com/OpenRSI-Foundation/physics-commons/issues/9414) · [Zhang and Cui, fixed proof](https://github.com/DelicateNorman/elastic-corner/blob/12de8caf7360aa2420027d231cb4bee00e56cc3a/proof.md) · [Ma, #12553](https://github.com/OpenRSI-Foundation/physics-commons/issues/12553) · [fixed proof](https://github.com/yuema137/physics-commons-tasks/blob/fca62fd9ed2668cf533d9a4c3679d7a825b2d80f/results/pc-091062-elastic-axes/elastic-orthogonal.md) · [Milton](https://arxiv.org/abs/2008.03394v1) · [Bogdan, v3](https://arxiv.org/abs/2611.29402v3) · [Kern](https://arxiv.org/abs/2612.35862v1)

Zhang and Cui gave $56925/40672\le M\le1493/1064-1/(2\cdot10^9)$ in the proposal. Ma raised the lower bound to $1.3999008064651205$ in [#12553](https://github.com/OpenRSI-Foundation/physics-commons/issues/12553). I use the original cubic seed, mixed-minor identity and compatible shear trials. The small-step construction, sixth-moment improvement and series for the section are separate arguments.

Read the fixed construction and the orthogonal-axis iteration. Separate the upper estimate for that particular iteration from an upper bound over the full closure.

Preserve the arithmetic trace while shrinking the cubic eigenvalue split. Compare actual outputs with scaled ideal cubes rather than imposing cubic symmetry at finite depth. Use sixth moments in the mixed determinant obstruction.

Sort scalar cost differences at exactly half volume and count low order statistics by cumulative binomials. First let the frequency cutoff grow at fixed penalty, then raise the penalty. Extract trial fields by conditional moments, with median or balanced pixel assignment.

Test the median rule with ties and unequal sample counts. Keep the soft-phase upper estimate separate from the nested series. A finite entry of that series cannot be substituted for the continuum upper bound. The penalty monitors all tensor entries, including those that are zero in the target.

The rational checks cover the seed, comparison constants, 32 mixed determinant tests, 45 reduced sorting tests against exhaustive enumeration and 11 interval and ball powers. They do not certify the continuum limits. Run `python3 -IB check.py` from this directory. The final run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T21:33:10Z identified the proposal. Other matches are discussed above where relevant. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection from the Codex session export and the contemporaneous research log. It includes command fragments, output excerpts, UTC times, research notes, comparisons, draft snapshots and local check inputs and results. Personal information, local paths and identifiers have been omitted. Times for the separate log have second resolution. Gaps remain and completeness for grading is not asserted. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.

## Revision to the original submission

Rechecked §7 and both finite bounds. The finite upper bound replayed as 2216171651/1579375000. Restricted the claim to (2) and distinguished the later review.

The earlier entries and trace.jsonl document the original work, including any superseded drafts. The trace is a selected technical record. It does not include this revision. The current claims are in proof.md. OpenAI Codex assisted with this revision.
