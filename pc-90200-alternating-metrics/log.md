# PC-90200 · Technical record

## Development on 2026-12-22 UTC

The initial public catalogue snapshot was taken at 14:35 UTC and the statement and relevant submission texts were checked again at 15:00 UTC. See [review.md](review.md) for the pinned sources. Searches covered PEPS uniqueness, positive tensor networks, maximal correlation and operator means. This was a targeted comparison.

Ordinary variance at all nodes left a mismatch after the polar identification. A two-leg calculation suggested minimizing over complex lifts of a Hermitian score. Expanding every edge as a link made it possible to alternate dual norms. The product-vector bound then replaced a maximally entangled rank-one calculation. I tested the sharpness of the local inequality with a pair of lowering operators and examined an oriented complete graph with five vertices. The scalar certificate needed the reciprocal change in the exceptional chart after the odds transformation.

## Internal checks

Use assertions. [scalar.txt](scalar.txt) records a separate exact implementation of the scalar certificate of Zhang and Cui. [checks.txt](checks.txt) records filtered link, derivative and example tests. The matrix argument is analytic.

Python 3.9.6, NumPy 1.26.4, exact integer and rational arithmetic. OpenAI Codex assisted with analysis, drafting and internal review. There is no official automated checker for this problem. These checks do not constitute independent expert review.

## Scope of the record

[Selected time-stamped technical excerpts](trace.jsonl) include intermediate artifacts and tests. Personal information is excluded. This is a selection, not a full session. Searches, edits and tool outputs are incomplete. The excerpts retain the development order and may contain preliminary statements. Times use UTC. The current files linked from the [entry point](README.md) supersede the excerpts.
