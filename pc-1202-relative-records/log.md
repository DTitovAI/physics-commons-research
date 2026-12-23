# PC-1202 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T11:47:17Z · specification. Read the PC-1202 statement and issue 2974 body. Go beyond a worked switch and a timelike lab criterion. Seek a general finite operational construction with explicit record semantics, reasoning under interventions, and a spacetime test separate from process normalization. Falsifier: an unsound cross-setting implication or a signal to an earlier joint accessible record. See the linked problem for the full specification.
- 2026-12-23T11:50:29Z · derivation. Read the augmented-circuit theorem, laboratory relative events, process matrix and controlled-order realization papers. Checked the scope of 2974 and related ordered and operational work. Search terms included Wigner friend indefinite order, operational records, spacetime closed labs and controlled order.
- 2026-12-23T11:54:59Z · derivation. From prior one-query checks to simultaneous report transport, a hidden joint signal and a nested counterexample. Looked up the standard probabilistic bisimulation argument.
- 2026-12-23T11:55:38Z · diagnostics. Computed amplitudes by reversible exchanges and a control Hadamard before grouping equal environment flags. Compared individual and joint laws, iterated support partitions, tested loss of coherence and the wrong treatment of an unannounced choice.
- 2026-12-23T11:57:07Z · derivation. Fixed process and readout ports, modal block test, universal two-table reduction and joint causal annihilator. Kept the physical realization as a separate proof obligation.
- 2026-12-23T11:57:55Z · proof. Closed the routed construction on occupied and vacuum sectors, compared known versus hidden cuts, and added an all-directions qubit test of the joint criterion.
- 2026-12-23T11:58:34Z · review. Checked the depth-two witness, physical channel realization with the input transpose, loss of route coherence and limits of the causal test against the prior manuscript.
- 2026-12-23T11:59:24Z · proof. Added a direct Gram representation for the common process from the path sum. Unobserved Kraus labels must use the same environment across timings, while accessible private registers remain open.
- 2026-12-23T11:59:50Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, indefinite order, quantum switch, augmented circuits and 2209.09281. Issue 2974 is the direct predecessor. Related ordered and operational work is identified separately. Other switch uses have different objectives. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Try to drop a context using just a marginal, leak a record of the visit time, and test forbidden influences on single outputs only. Each shortcut fails on an explicit control. Check the physical implementation separately from the normalized abstract process.

Final reproduction in this folder used Python 3.9.6 standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The exact script checks 16 switch settings, loss of path coherence, a joint total variation distance of 1/2 despite unchanged marginals, the partition sequence 2, 4, 6, all twelve qubit channel variation directions and classical controls.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
