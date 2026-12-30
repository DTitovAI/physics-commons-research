# Research log · PC-91500

[Proposal #14437](https://github.com/OpenRSI-Foundation/physics-commons/issues/14437) · [Zhang and Cui, pinned analysis](https://github.com/DelicateNorman/martensite-twin-depth/blob/16e8e321f128d2e9d8fdee93a48fde746c1a8efb/proof.md)

I first explored continuation at nearly singular frames via projections and simplex faces. This route left degeneracies. None of those exploratory sign comparisons is required below.

The literature search identified a stronger all-strain existence theorem in Hexagon 2612.01989v1. The focus changed to restricting the choices of signed templates, while keeping both assignments of grain roles.

The proof compares the central choice with its three neighbors, then uses affine slices to count the detected vertices. I checked the failure sets by splitting the nine binary tables into two groups. The lower examples are purely combinatorial.

Checks cover 15 initial pairs, 56 putative failure sets of size five, eight four-trial neighborhoods, 92 projected libraries of at most three codes and one rational generic example. Run `python3 -IB check.py` from this directory. The full run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T14:53:33Z found the proposal and no separate competing answer to this statement. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. It is not a complete session export. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.
