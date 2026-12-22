# PC-14291 · Technical record

## Development on 2026-12-22 UTC

I separated the right limit in center intensity from the same-radius periodic supremum. At exact contacts I tested a three-slot orientation, then the remaining saturated part using independent deletion and equilibrium stresses. Equal axial velocities made the first displacement inconclusive. A second transverse displacement resolves that degeneracy. I tested subsets with large induced degree and the sign of the second variation.

## Internal checks

Compare with [checks.txt](checks.txt). There are 3,454 matching comparisons, 3,125 Hessian checks and 12 tests of equal axial slides. These test finite steps only. The infinite-volume and finite-cover arguments require mathematical review.

Python 3 for exact finite matching and geometric diagnostics. OpenAI Codex assisted with analysis, drafting and internal review. There is no official automated checker for this problem. These checks do not constitute independent expert review.

## Scope of the record

[Selected time-stamped technical excerpts](trace.jsonl) include intermediate artifacts and tests. Personal information is excluded. This is a selection, not a full session. Searches, edits and tool outputs are incomplete. The excerpts retain the development order and may contain preliminary statements. Setup notes are restricted to this problem. Where a path is normalized or a file excerpted, the original and excerpt digests are distinguished. Times use UTC. The current files linked from the [entry point](README.md) supersede the excerpts.
