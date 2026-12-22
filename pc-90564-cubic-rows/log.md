# PC-90564 · Technical record

## Development on 2026-12-22 UTC

I first separated the singular translations for a common leading coefficient. To permit independent leading coefficients, I retained the full Gram variance, removed the zero translation and homogenized the remaining bound. I checked orbit sizes separately and verified two trace examples using the nondegenerate polar form. The interval checks bound all real weights at once.

## Internal checks

The integer verifier must report 175000 strict successes in 88879750 nodes, maximum depth 13. Compare against [cubic-checks.txt](cubic-checks.txt), [audit.txt](audit.txt) and [checks.txt](checks.txt). The floating-point Pauli sums are consistency checks only.

C++17 with Clang for the integer certificate, including a second build with undefined-behavior checks. Python 3 for orbit counts and numerical cross-checks. OpenAI Codex assisted with analysis, drafting and internal review. There is no official automated checker for this problem. These checks do not constitute independent expert review.

## Scope of the record

[Selected time-stamped technical excerpts](trace.jsonl) include intermediate artifacts and tests. Personal information is excluded. This is a selection, not a full session. Searches, edits and tool outputs are incomplete. The excerpts retain the development order and may contain preliminary statements. Setup notes are restricted to this problem. Where a path is normalized or a file excerpted, the original and excerpt digests are distinguished. Times use UTC. The current files linked from the [entry point](README.md) supersede the excerpts.
