# Research log · PC-91388

[Proposal #13663](https://github.com/OpenRSI-Foundation/physics-commons/issues/13663) · [Kang, version 1.1](https://raw.githubusercontent.com/d3741141-arch/e24-graph-state-local-equivalence/7f45a687cbbc31e4d7b1d42bf9db7c8b04b6ab8d/paper/E24.pdf)

I sought both a small obstruction and a descent for all smaller graphs. A search over logical blocks of fixed total charge first gave a 1699-row construction at residue zero. Allowing residue two and imposing total mass zero mod 16 led to a 1042-point table. A weaker total condition in an exploratory search had produced a spurious single-column answer, which was discarded.

I searched for alternating six-dimensional faces invisible to all incidence tests through degree five. Two 343-point layers each lost 161 points. Affine coordinates then allowed deletion of the origin and units. I checked the axis argument by disjoint row bases and recomputed the parity of the five toggles.

For the opposite bound I used the odd support and dualized failure of a descent modulo eight. The two quadratic cases require an extra argument about the even masses outside the span. The six-bit slice and the projection test cover these cases. Weight 128 is outside the strict range of the classification used.

The check constructs the signed support, tests 68406 moments of degrees zero through five, the odd pairing and two disjoint row bases. It also checks quadratic restriction ranks for weights 112 and 120. The universal exclusion below 127 relies on the proof and the cited low-weight theorem. Run `python3 -IB check.py` from this directory. The full run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T17:37:38Z identified the proposal. Related keyword matches concern different questions. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. Coverage is limited to the selected technical events. The full session is outside this selection. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.

## Revision to the original submission

Identified the earlier graph pair in the cited repository, counted its 18 sites and 2194 distinct rows, and replayed the checks for the present bounds. Updated the numerical comparison.

The earlier entries and trace.jsonl document the original work, including any superseded drafts. The trace is a selected technical record. It does not include this revision. The current claims are in proof.md. OpenAI Codex assisted with this revision.
