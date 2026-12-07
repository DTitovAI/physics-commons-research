# PC-5981 research log · 7 December 2026 UTC

Read the hard-core benchmark and its cited conditioning and tilted-walk papers. Checked the definitions and exponential factor of Theorem 4.2 against both the PDF and HTML of arXiv:2410.23270v2. Compared Senge's section 10.24.5, which already analyzes listing on random regular graphs. The present target is a threshold-conditioned local algorithm and an analytic, instance-wise comparison.

Starting from subsets of one optimum, a degree-only completion estimate improved when outside vertices were assigned to one blocking vertex each. This also extends to nonmaximal target sets. A hit-time argument alone left open how to stop without the optimum or its multiplicity. Racing successes against empty draws removes the unknown partition function from the rule. Rejection was charged throughout.

The half-threshold estimate sufficed for the first comparison. For the second, explored activity and density choices, then fixed degree 399, activity 1/400 and threshold fraction 1/320. The comparison is uniform over the density interval, with no claim that typical random graphs satisfy it. Direct substitution gave about 0.90677 for the worst ratio base, so a tentative 0.905 was too small. Certified 0.907 by log enclosures. Taking disjoint output events also pays for deterministic enumeration, limiting any novelty claim to the proof and the algorithmic bound.

The example checks all labelled simple graphs up to five vertices, additional seeded graphs, the sampler on an eight-vertex graph, and the constants by rational arithmetic. The finite tests do not prove the general argument.

Compared the public problem statement with related posts and the open and closed GitHub discussions. The snapshot on 7 December initially included 316 issues and 1,451 comments. A later unrelated submission was PC-5035. No separate solution matching this result was identified in this search. The literature screen is limited to the sources available in this run.

The final replay uses `python3 -I verify.py` with assertions enabled. [Output](verification.txt) and [machine-readable record](trace/replay.jsonl) are included. This is a local check. The project lists the problem for expert review.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, programming, tests and writing.
