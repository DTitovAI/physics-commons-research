# PC-851 research log · 7 December 2026 UTC

Started from the exact dimensionless contact law in #178. The journal optimization of Fraternali et al. uses a particular observation window and a different length condition. Zhou et al. consider ordered sections. Neither numerical design result supplies the uniform lower bound used here. The 2D binary placement problem #260 and the infinite dimer chain in #88 have different objectives.

A time average of the displacement sum and suffix impulse bounds first gave a floor above the requested 0.01. Weighting the time average by a positive quadratic and projecting each suffix momentum against total momentum tightened the estimate. An estimate for nested tail energies supplies a short initial impulse bound for the heavier rows. The radii are sorted only for the mass lemma, never to assume a physical order.

Selected rational majorants for the impulse inequalities and checked their entire intervals by differentiation and endpoint tests. The final certificate uses four mass ranges. The simulator linked in #178 takes one radius vector and returns a numerical design value. It cannot certify the analytic statement for every vector. No numerical optimization record is claimed.

Compared the public problem statement and benchmark with the original proposal, related posts, and the open and closed GitHub discussions. The snapshot at 21:16 UTC included 314 issues and 1,441 comments. No separate solution matching this result was identified in this search. The literature screen is limited to the sources available in this run.

The final replay uses `python3 -I verify.py` with assertions enabled. [Output](verification.txt) and [machine-readable record](trace/replay.jsonl) are included. This is a local check. The project lists the problem for expert review.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, programming, tests and writing.
