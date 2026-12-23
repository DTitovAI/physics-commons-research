# PC-90635 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T07:42:38Z · specification. Seek a lower bound of 1e-8 on the circuit-level threshold of the simultaneous union-find decoder, uniform in local stochastic Pauli noise. Check the original graph, boundary stopping and single-fault geometry. Catalogue text omitted. See the linked problem.
- 2026-12-23T07:52:14Z · derivation. Separate the parity time bound from the cost to lift a shortened path. Use dyadic thresholds and representative fault locations.
- 2026-12-23T07:55:14Z · diagnostics. Propagated every nonempty component subset at each allowed location for d=3,5,7,9. Checked a small boundary graph including reabsorption, and certified the numerical constant.
- 2026-12-23T07:57:00Z · proof. Specified joint final Z readout, charged growth to crossings, bounded the metric change and summed dyadic witnesses.
- 2026-12-23T07:59:12Z · path check. The initial small graph did not isolate long-distance reabsorption. Added long path cases and explicitly tested that an archived cluster grew into a larger one by absorption. Also checked arbitrary-endpoint lifting.
- 2026-12-23T08:00:43Z · review. Checked end conditions, possible failures, numerical factors and comparison with earlier work. Recorded the limits of the internal tests.
- 2026-12-23T08:01:09Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, proposal 5040, union-find, UF decoding, surface-code threshold and the reference paper. The nearby problems #1636 and #3708 concern a repetition-code model and a bicycle code, respectively. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Tested late readout errors, Pauli components on both CNOT participants, reactivation of previously settled pieces, parity invisible to a detector and losses in lifting compressed paths. The initial small graph did not isolate absorption over a long path. The added path tests observe it explicitly.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The supplied script checks the threshold arithmetic, propagates all single-location component subsets for d = 3, 5, 7, 9 and tests 512 small-graph error sets plus four path examples including reabsorption.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
