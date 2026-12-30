# Research log · PC-91426

[Proposal #14111](https://github.com/OpenRSI-Foundation/physics-commons/issues/14111) · [Zhang and Cui, original proof](https://github.com/DelicateNorman/kerr-five-diameters/blob/c682a678155b89e2e2f3b35845405de6db55d426/proof.pdf)

I compared the five-data question with the projected curve and ring-shape literature. In particular, Hioki studies a connected segment of positive length. The target here is a numerical lower bound with five labelled widths, two independent means and two angles.

The direct difference has unknown components along the constant and first harmonic. Inverting each scalar width instead converts a change in the line-of-sight parameter into a velocity on squared projections. A trial computation suggested curvature tests. They need to hold away from the expansion at zero.

I varied the rate of scale change between zero and a barrier. This separated an intermediate matching case from two cases in which a capped inverse has to be ordered. The second harmonic and a signed first-harmonic weight control different obstructions.

I used the mean and squared half-difference of the two radii to avoid division by a small spin. The low radius still creates a degeneracy at the other end. A second differentiation chart factors out that degeneracy before testing signs. Both covers were repeated with distinct rounding rules.

The driver checks the scalar polynomial and margins, then runs two complete covers using different subdivision rules, switch points and outward rounding. Both must reach PASS. The 392 additional rational tests check algebra only. The interval program in [check.cpp](check.cpp) is part of the proof. Run `python3 -IB check.py` from this directory. The final run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T18:12:59Z identified the proposal. Related keyword matches concern different questions. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. Coverage is limited to the selected technical events. The full session is outside this selection. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.
