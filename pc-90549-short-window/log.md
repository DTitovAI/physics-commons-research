# PC-90549 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T14:11:02Z · target. Test a negative answer on pi<T<3pi/2. Prior 5400 uses a second control pulse over a half-period. In the shorter overlap seek pairs of times with no redundancy. A high-mode step evolves by a half-circle multiplier. Test a lacunary target against its two traveling phases.
- 2026-12-23T14:11:24Z · derivation. Derived the folded two-column symbol. Its resonance depends on the half-window integral, not on the whole control. The final test must also exclude a zero integral on every interior window.
- 2026-12-23T14:12:20Z · derivation. Closed the argument using a uniformly small fixed-row residual and energy bounded on the whole shifted sequence. Packet width is fixed before choosing a carrier. Countably many phase meshes remove the unknown-control dependence.
- 2026-12-23T14:13:56Z · proof. Completed the uniform propagator and countable single-target construction. An initial formatting call failed before writing. Recovered the scientific text and appended the packet proof.
- 2026-12-23T14:14:28Z · diagnostics. First wrong-fold negative control used an unrealistic absolute threshold at a near-zero angle, where even the wrong fold has nearly parallel columns. Test at pi/4 instead. The actual ray phases, determinant, and Hermite tests passed.
- 2026-12-23T14:14:35Z · diagnostics. Hermite recurrences, 84 time folds of a piecewise constant signal, the transverse tests, packet normalization, and mesh energy. The wrong-fold comparison now uses a nonresonant input with an order-one determinant.
- 2026-12-23T14:20:51Z · review. Recomputed the determinant as a sine of a real angle. Checked control-uniform tails, ordering of bandwidth and carrier, the energy norm and zero-shift degeneracy separately.
- 2026-12-23T14:23:09Z · proof. Display math delimiters made Markdown compatible.
- 2026-12-23T14:26:29Z · review. Separated the comparison with projected regularity and long-time reachability from the claimed short-time obstruction.
- 2026-12-23T14:28:37Z · diagnostics. Added the real even and odd row determinant from the internal review to the 84-center check. The new assertions pass with unchanged output.
- 2026-12-23T14:28:37Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, the step oscillator, bilinear quantum harmonic oscillator and 2504.16641. The direct matches were #4838 and #5400, with #3871 found by topic. We used the issue and summary for #4838 and the proof and accompanying materials for #5400. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

The first negative control tried to distinguish the wrong sign too near a vanishing determinant. The corrected diagnostic uses a nonresonant angle. The internal review also checks the order of limits, the case of vanishing shift and the cost of a single target covering all possible controls.

Final reproduction in this folder used Python 3.9.6, standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The standard-library script tests the limiting entries by Hermite recurrence, the ray phases at 84 centers, the real and complex determinant tests, an incorrect-fold control and packet normalization. These finite diagnostics do not establish the infinite-dimensional theorem.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators are records of discovery, not additional references. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
