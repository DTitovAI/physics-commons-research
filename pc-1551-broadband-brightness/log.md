# PC-1551 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T11:14:25Z · plan. Read the problem and the earlier submission. Set the full-answer criterion, scope, falsification test and stopping condition. The joint planning file was omitted.
- 2026-12-23T11:15:04Z · specification. Read the coherence card, Miller brightness theorem, roadmap and Q. Qian equal-input method. Replayed 3025-check.py unchanged. With unequal spectra prefix error alone need not work. See the linked problem for the full specification.
- 2026-12-23T11:15:24Z · derivation. First analytic construction and proposed falsification controls.
- 2026-12-23T11:19:25Z · frame. Derived the all-subset inverse, an elementary trace lower bound and crossing control by an eigenangle cut. Located the interpolation failure at opposite phase choices.
- 2026-12-23T11:21:53Z · proof. Derived finite guard-path estimate and power laws. The four-port source supports every normalized shape at power 2 by the ordered inequality q_i <= 1/i. Equality at the upper band edge for I/4.
- 2026-12-23T11:22:54Z · diagnostics. Enumerated bounded integer spectra with rational inverse checks. Tested complex rectangular contractions and the physical FFT/delay circuit at crossings and rank loss. The finite residuals are illustrative.
- 2026-12-23T11:24:08Z · example. Specialized the bound to fixed target controls with 8192 active paths. Tested flat, pure and intermediate controls against three complex output bases.
- 2026-12-23T11:25:04Z · review. Internal falsification review and scope comparison with the original question, pinned predecessor and literature. Analytic claims and finite numerical tests separated.
- 2026-12-23T11:25:58Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, cross-spectral density, incoherent sources, brightness theorem and equal radiance. The search found Qian #3025. Its archived example program was run locally and matched its recorded output. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Prefix tests miss an error of 0.2 for caps (6,2,2) and target powers (4,3,3). Direct transfer interpolation can go dark. Omitting the guard path aliases a cosine moment. The optical checks combine amplitudes before computing output covariances.

Final reproduction in this folder used Python 3.12.14 and NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Tests include 3,694 exact integer cases with three inverse tolerances each, 150 complex matrix tests, three controls on the fixed source, and end-to-end Fourier propagation across brightness crossings and rank loss.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
