# PC-2239 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T17:49:36Z · target. Cancel unknown drive covariance by a cut response to two copies of the same pulse. Check locality before inversion and a converse for fixed counters.
- 2026-12-23T17:50:30Z · window. Find a volume-independent output window estimate and identify the derivative obstruction for fixed counters.
- 2026-12-23T17:52:01Z · diagnostics. Test both orientations, singular open boundaries, correlated drives, disorder, a rotated detector and a dropped cross term.
- 2026-12-23T17:55:33Z · proof. Derive the uniform detector and buffer estimates, optional Gaussian error budget, and calibration converse by two variations of the pulse map.
- 2026-12-23T17:58:35Z · crosscheck. Bound the omitted exponential series by a geometric tail. Check the stated finite-window and covariance constants.
- 2026-12-23T17:59:38Z · review. Test the global-inversion pitfall, cross-correlation requirement, perturbation class, detector bias and sampling limitations. Distinguish earlier cut and loss formulas.
- 2026-12-23T18:00:33Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, spectral winding, point gaps, quantized response, cut indices, loss counters, disordered chains and pulse measurements. The matching intake was #2992. Directional amplification and winding inference from other data have different observables. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Attempt to defeat the measurement by a singular finite filter, dense launch correlations, local basis rotations and loss of the common input. Test the finite-window coefficients and the Taylor tail independently.

Final reproduction in this folder used Python 3.12.14 and NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script covers signed shifts with singular open filters, disorder, correlated inputs, a half-drive variant, Gaussian samples, a numerical error budget and controls for one-port readout and broken pairing.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
