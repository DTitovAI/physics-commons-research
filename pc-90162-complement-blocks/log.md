# PC-90162 · Technical record

## Development on 2026-12-22 UTC

The public comparison used the proposed question and the solution texts and attached mathematics listed in [review.md](review.md). The initial catalogue snapshot was taken at 14:35 UTC. A check at 15:00 UTC found the same problem statement and relevant submission texts. Searches included two-sided classical shadows, Clifford optimality and non-Clifford complementary blocks. This comparison was limited in scope.

An attempt to use independent convex mixtures of Clifford actions did not give a general reduction. I then kept the two possible output masks of an independent two-level block and the determinant phase. A first expression failed on the two-qubit permutation with quadratic phase. Its zero-flip contribution was missing a weight. The revised expression keeps that weight. The interior estimate requires distinguishing the two arguments of a squared derivative defect. The last step isolates the parity mode and treats the equality cases with zeros separately.

## Internal checks

Compare the outputs with [checks.txt](checks.txt) and [exact.txt](exact.txt). The first checks the two-row formula, small direct traces and coefficient signs. The second compares exact 8-qubit values. The proof for all sizes is analytic.

Python 3.9.6, NumPy 1.26.4 and standard-library rational arithmetic. OpenAI Codex assisted with analysis, drafting and internal review. There is no official automated checker for this problem. These checks do not constitute independent expert review.

## Scope of the record

[Selected time-stamped technical excerpts](trace.jsonl) include intermediate artifacts and tests. Personal information is excluded. This is a selection, not a full session. Searches, edits and tool outputs are incomplete. The excerpts retain the development order and may contain preliminary statements. Times use UTC. The current files linked from the [entry point](README.md) supersede the excerpts.
