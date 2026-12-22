# PC-15171 · Technical record

## Development on 2026-12-22 UTC

I first isolated the loss from dropping every center near a chart boundary. I then computed the joint exclusion law for two bisectors and bounded the cap of possible competitors. A coarse quadrature missed the diagnostic tolerance. Refining the quadrature passed the original tolerance. The analytic interval certificate uses exact fractions. The supplemental weak Poisson criterion uses the separate contact argument.

## Internal checks

Compare with [checks.txt](checks.txt). The interval bounds use rational inequalities. A separate consistency test compares two angular formulas at 16 sample points. The cap test checks 9,240 signed cases plus 12 collinear equalities.

Python 3 for rational interval checks, signed cap tests and numerical quadrature. OpenAI Codex assisted with analysis, drafting and internal review. There is no official automated checker for this problem. These checks do not constitute independent expert review.

## Scope of the record

[Selected time-stamped technical excerpts](trace.jsonl) include intermediate artifacts and tests. Personal information is excluded. This is a selection, not a full session. Searches, edits and tool outputs are incomplete. The excerpts retain the development order and may contain preliminary statements. Setup notes are restricted to this problem. Where a path is normalized or a file excerpted, the original and excerpt digests are distinguished. Times use UTC. The current files linked from the [entry point](README.md) supersede the excerpts.
