# PC-14511 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T18:46:23Z · target. Inspect the full transfer before compressing to resolved breaks
- 2026-12-23T18:50:17Z · inversion. Compare analytic branches of the full sum and finite-band alternatives.
- 2026-12-23T18:53:53Z · conditioning. A trial floor of 1e-6 for the normalized smallest singular value failed. Recheck the observed value near 1.65e-7 by direct differentiation.
- 2026-12-23T18:53:53Z · diagnostics. The analytic Jacobian and two difference steps agree. Cross-check compensated spectra, curvature, foreground columns, low-only and inversion limits.
- 2026-12-23T18:54:28Z · separation. Separate latent shape parameters from the exact sum by analytic branch comparison.
- 2026-12-23T18:55:05Z · proof. Map partial observations, derive shape-error thresholds and construct the finite-bin joint test.
- 2026-12-23T18:57:36Z · review. Challenge the separation proof with blended tails, calibration freedom, a compensated scale pair and low-branch nonuniqueness.
- 2026-12-23T18:59:10Z · sensitivity. Certify a testing obstruction under ideal three-channel Gaussian measurements by a rational sum over every positive Fourier bin.
- 2026-12-23T19:01:02Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, sound shell, turbulent duration, phase-transition reconstruction, calibration, bubble walls and spectral breaks. The number search found 3932. The related collision and hydrodynamic questions 1442 and 5263 have a different target. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

The initial conditioning test failed a proposed numerical floor. Differentiate directly and compare at two step sizes. Compare the physical join, smoothed effective break and low-only plateau before claiming temperature sensitivity.

Final reproduction in this folder used Python 3.12.14 and NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script verifies both acoustic branches, the compensated spectra, low-branch ambiguity, a noisy-direction projection and the analytic Jacobian. It certifies the four-year bound with rational panel arithmetic.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
