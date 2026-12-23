# PC-5665 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T16:44:48Z · target. Check the finite-range realization, all intermediate times and the effect of overlapping scattering phases.
- 2026-12-23T16:46:42Z · synthesis. Create a three-spin phase by short gates with uniform bounds on every prefix and control of all spatial dimensions.
- 2026-12-23T16:47:17Z · lanes. Generalize pair counting to overlapping binary phases and arbitrary superpositions of finite operators.
- 2026-12-23T16:51:13Z · diagnostics. Test real-space lane ranks, spectra, echo signs and counts of separated pairs.
- 2026-12-23T16:53:24Z · derivation. Prove the crossing formula for general finite observables including exceptional tracks and finite sections.
- 2026-12-23T16:54:04Z · proof. Control every incomplete word and arbitrary intervals, count the split pairs and convert the stage number to physical layer time.
- 2026-12-23T16:55:02Z · variation. Test robustness to independently varying pair angles and clock counts, keeping exact gate synthesis.
- 2026-12-23T16:55:47Z · review. Stress-test observable superpositions, normal rank losses, echo micromotion and the order of limits.
- 2026-12-23T16:58:33Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, operator entanglement, collision gas, logarithmic growth, integrable dynamics, dephasing and localization. The same-card result was #4209. Purity observables in other circuit tasks are different targets. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

The rank of four sets of translated edges drops to one per step. Direct distant gates would fail the range condition. Simple swap transport could violate localization at times inside an increment. We checked the echo algebra and controlled all prefixes before converting the distance scale to time.

Final reproduction in this folder used Python 3.12.14 and NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Tests cover crossing ranks up to length 100, finite spectra, Pauli transport, pulse costs and lattice counts through dimension four.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
