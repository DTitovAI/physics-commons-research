# PC-8644 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T14:16:19Z · target. PC-8644 asks about actual or planned data. Test a single PTA at fixed total mean signal with a discrete population and a continuous Gaussian component. Require calibrated false alarms, held-out mixture power and leakage/noise controls, with no independent observed skies.
- 2026-12-23T14:17:47Z · derivation. Fixed the array, statistic and mixture grid before running the simulations. Expected quadratic excess should be proportional to the square of the binary mean-power fraction at fixed population shape.
- 2026-12-23T14:18:50Z · diagnostics. The simultaneous polynomial-plus-harmonic fit failed an inversion check (condition number about 7.75e6). The shortened angular control also used the full pulsar count in its phase array. Compare windowed projection before estimating power, and correct the test shape.
- 2026-12-23T14:19:23Z · diagnostics. Comparing four projection variants showed that the joint fit has maximum leaked-to-expected mean ratio 1.011 and condition 1.4091 for the dimensionless relative-power map. Rescaled it before inversion and kept the planned observing model. Pilot uses 599 calibration skies and 256 validation skies per design. Freeze statistics before independent production runs. Change production RNG streams to avoid reusing the pilot.
- 2026-12-23T14:20:00Z · diagnostics. Primary forecasts with independent seeds. A smooth 20 percent amplitude increase produces 1334/4096 false positives under the nominal 100 ns combined test. Add a separate uniformly valid guard over the rectangle [0.8,1.2] x [1,2] of signal and red amplitudes, with new calibration and evaluation streams.
- 2026-12-23T14:21:12Z · diagnostics. Guard via bilinear polarization of corner residuals. Fresh calibration and held-out skies. The first comparison command failed by reading past the shorter file. A line-for-line check confirmed all original production rows identical before the two new guard lines.
- 2026-12-23T14:23:09Z · proof. Single-sky forecast, squared dilution of the excess quadratic mean, continuous nuisance bound from ten pairings and simultaneous Monte Carlo error for the displayed validation grid.
- 2026-12-23T14:26:29Z · review. Checked normalization, all 42 rates, missing mixed terms in corner-only bounding, rank ties and scope. Clarified the amplitude stress and attributed the prior contrast.
- 2026-12-23T14:28:53Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, spectral discreteness, second differences, 2308.08546 and 2610.08906. The direct prior contribution is #3934. The other number match, #3982, cites #3934 in a different problem. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

A raw inversion test exposed severe scaling and a six-direction test exposed an array dimension error. After correction, a deliberate amplitude mismatch exposed false alarms despite the zero-diagonal spatial weights. The guarded rule uses separate calibration and validation draws. The review checks cross terms, rank calibration and the difference between expected excess and power.

Final reproduction in this folder used Python 3.12.14 with NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Run the script with no arguments for all forecasts. The optional --controls flag runs only the angular, timing, covariance and on-grid controls. Calibration uses 7,999 simulations per rule, independent of the 4,096 validation draws per setting. Section 7 includes simultaneous Monte Carlo uncertainty. Floating-point details may vary across numerical libraries.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators are records of discovery, not additional references. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
