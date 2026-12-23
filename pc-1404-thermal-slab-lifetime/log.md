# PC-1404 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T16:44:47Z · target. Compare a warm code-only decoding guarantee with a finite logical path through the fluctuating mediator.
- 2026-12-23T16:45:37Z · parity. Use even top parity to double the depth cost. Compare every lifted starting state with its logical translate.
- 2026-12-23T16:47:16Z · response. Check propagation of a mediator-only change without conditioning on the subsequent clock schedule.
- 2026-12-23T16:48:21Z · magnet. Separate ordinary magnetic interaction from the sector constraint, and distinguish preparation from access at retrieval.
- 2026-12-23T16:50:38Z · diagnostics. Check path energy increments, parity across a cut and the thermal propagation coefficient on finite instances.
- 2026-12-23T16:51:59Z · derivation. Specify thermal limit, constrained partition ratio and propagation through a coefficient of the unconditional remote syndrome response.
- 2026-12-23T16:52:37Z · proof. Complete the pathwise boundary witness, two equilibrium counts and label-character lifetime converse.
- 2026-12-23T16:55:26Z · review. Compare symmetry protection and thermal coding precedents. Test the parity, collective decoding and passive-flag objections.
- 2026-12-23T16:56:53Z · rows. Use the translated-loop idea in Qian #4302. Check disjoint move labels in the full vertical strips, across positions and rows, for the stronger upper bound.
- 2026-12-23T16:57:16Z · refinement. Sum the character comparisons over disjoint move labels. Get a uniform fixed-depth ceiling and an explicit logarithmic sufficient depth. Distinguish #4302 and #2571.
- 2026-12-23T16:58:33Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, thermal error mediator, protected quantum memory, magnetic slab, loop comparisons and code-only decoding. The same-card result was #3111. The character comparison in #4302 and the controller-gated memory of #2571 are relevant precedents. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Test the odd crossing against global parity, many small components against collective decoder failure, and the surviving-label objection using all four logical characters. A single moving strip comparison left a polynomial area loss. Summing the translated strips removes it.

Final reproduction in this folder used Python 3.12.14.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script tests 3926 prefix energy comparisons, a parity obstruction, exact remote-response coefficients through five faces and distinct move labels on translated strips.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
