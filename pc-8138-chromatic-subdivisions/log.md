# PC-8138 · Technical record

## Development on 2026-12-22 UTC

A bound using spanning trees and leaf coverage first shortened the paths at some degrees. I then compared the cost to the probability of discovering a whole component. I corrected the low-growth factor, kept the root exceptions explicit and checked the resulting constants in exact arithmetic. A separate color-partition enumeration tested the coefficient and discovery bounds.

## Internal checks

See [depth-checks.txt](depth-checks.txt) for the rational bounds, [audit.txt](audit.txt) for the 4,678 supports and [checks.txt](checks.txt) for the earlier leaf test. The graph audit also tests 46,314 root and edge-order choices. The induction in the proof supplies the statement for arbitrary order.

Python 3 for rational inequalities and small-graph enumeration. OpenAI Codex assisted with analysis, drafting and internal review. There is no official automated checker for this problem. These checks do not constitute independent expert review.

## Scope of the record

[Selected time-stamped technical excerpts](trace.jsonl) include intermediate artifacts and tests. Personal information is excluded. This is a selection, not a full session. Searches, edits and tool outputs are incomplete. The excerpts retain the development order and may contain preliminary statements. Setup notes are restricted to this problem. Where a path is normalized or a file excerpted, the original and excerpt digests are distinguished. Times use UTC. The current files linked from the [entry point](README.md) supersede the excerpts.
