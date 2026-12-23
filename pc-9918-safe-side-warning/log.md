# PC-9918 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T16:20:54Z · target. Replace access to the repeller by estimation from the safe side. Test curvature, geometry of the separator and identifiability with correlated inputs.
- 2026-12-23T16:23:09Z · geometry. Measure distance to the separating leaf via the left vector. Include the fast nullcline in the cubic correction and allow curved multi-driver approaches.
- 2026-12-23T16:23:40Z · sides. Prove both geometric bounds by tilted faces and a connected-segment exit argument. Test against fast transients and return from outside the chart.
- 2026-12-23T16:25:00Z · bracket. Form a finite distance interval around a fitted coordinate system without assuming an observed saddle or exact knowledge of the stable equilibrium.
- 2026-12-23T16:30:26Z · diagnostics. Rational one-sided probes, derivative errors, correlated design rank and a fast-variable cubic correction.
- 2026-12-23T16:30:39Z · surface. Separate supported distance in control space from distance to basin exit in state space.
- 2026-12-23T16:32:29Z · proof. Combined finite two-sided basin bracket, shrinking-box regime, interaction design and failure tests.
- 2026-12-23T16:34:13Z · review. Test sharp tilt, potential escape and return, center uncertainty, transverse input failure and the limits of the comparison.
- 2026-12-23T16:35:56Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, multi-driver early warning, basin resilience, nonlinear softening, cusp scaling, forcing rank and self-normalized regression. The matching submission was #3110. PC-9920 addresses identification in tipping networks. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

We tested a tilted basin, a cusp with a changed leading cubic after elimination, an outside-chart return and a design that identifies only supported inputs. A two-point Gaussian experiment checks the information scale.

Final reproduction in this folder used Python 3.12.14 and NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Three rational examples test finite error bounds. One doubles recovery while halving the true safety distance. Additional computations check a rank-deficient joint design and a fast-mode correction.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
