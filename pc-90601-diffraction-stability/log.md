# PC-90601 · Technical log

## Work on 22 December 2026 UTC

- 2026-12-22T21:03:21Z · selection. PC-90601. Compared proposal 4452 and arXiv:2609.30825v1 Sections IV–V, VIII, and the sampling result of Huang and Li. Target the constant version by controlling a fixed small fraction of rows in every direction. Direct union on flat vectors cannot be summed naively across levels. Test a delayed tangent expansion of the upper squared tail. Stop if earlier-block entropy or the adaptive support selection leaves a dimension loss.
- 2026-12-22T21:03:39Z · uniform estimate. Key comparison. Lag the gradient, keep the old part intact and charge recent increments by their individual norms. Tests must include a direction supported across many scales.
- 2026-12-22T21:08:27Z · preliminaries. Fixed conventions, proved the two concentration bounds for independent complex entries and for independent whole masks.
- 2026-12-22T21:09:02Z · adaptive rows. Derived (5) with the normalization of the conditional pairing explicit. The supremum in (8) includes every continuation before the union over prefixes.
- 2026-12-22T21:09:23Z · complete argument. Truncate the fixed direction before the adaptive erasure. Choose certificate tolerance after the tangent lower bound. Absorb trace and tangent errors for unrestricted PSD competitors.
- 2026-12-22T21:16:00Z · proof. Stress tested the full proof including phase conventions, non-power-of-two lengths, trace residual, mask-aligned directions and the single-row obstruction.
- 2026-12-22T21:23:18Z · review. Audited arbitrary PSD rank, the adaptive row choice and all probability quantifiers. Wrote the two-index sum in (8) with separate index ranges.
- 2026-12-22T21:23:50Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.
- 2026-12-22T21:28:56Z · second derivation. Re-derived the key prefix bound by an exposure martingale, including the cost of replacing a complex entry and a normalization check.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, coded diffraction, PhaseLift, Fourier masks, arXiv:2609.30825, arXiv:2608.02450 and dimension-independent lower isometry. [The approximate basis design problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3521) and [tomography with few settings](https://github.com/OpenRSI-Foundation/physics-commons/issues/3577) have different targets. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

A mask-aligned row rules out a naive proportional-energy bound. The review checks mask-dependent supports, logarithmic factors, phase conventions, the truncation order and the full-rank residual.

Final reproduction commands in this folder, with Python 3.9.6 and the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Verified two fourth-moment identities on the complete 625-mask support of one four-coordinate example, 234 block decompositions, 166,572 rowwise Taylor tests and 13 PSD decompositions. The finite checks are supplementary.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
