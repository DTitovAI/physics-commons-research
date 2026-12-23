# PC-2240 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T17:47:57Z · target. Choose the frequency edge. Test local weak perturbations and opposite parities for an exact strong recycling construction.
- 2026-12-23T17:51:18Z · edge. Check the local-norm theorem for complex perturbations and derive a same-no-jump family with uniform spectral separation in the full space.
- 2026-12-23T17:52:35Z · diagnostics. Check the local loss, both parity orientations, critical twist and a discretized common-twist computation in two half-filled interacting layers.
- 2026-12-23T17:54:14Z · proof. Apply the uniform local fermionic norm criterion, establish the full operator-space block estimate, and distinguish a surviving path and a forced closing.
- 2026-12-23T17:56:03Z · crosscheck. Direct small-system build with every operator component. Compare the extremal block, trace identity, gap penalty and signed mass shifts without assuming the reduced formula.
- 2026-12-23T17:59:15Z · review. Separate the matched-twist edge from transport, check local norm hypotheses, charge filling, the other spin blocks and the noncentral action against the prior criteria.
- 2026-12-23T18:00:33Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, Liouvillian topology, effective non-Hermitian dynamics, jump terms, Chern numbers and uniform spectral stability of interacting fermions. The matching intake on this card was #3023. The adjacent loss measurement and antiunitary questions have different targets. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Test vectorization signs and trace preservation, remove the partner jump, compare the entire operator space and verify the stability hypothesis at both full-Fock edges. The numerical interaction is illustrative and the analytic interval is specified separately.

Final reproduction in this folder used Python 3.12.14 and NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks the local cancellation and missing-partner control, builds the 64-dimensional one-cell generator directly, locates the free crossing, and finds 2, 2 and 1 for the initial and final lines on an illustrative small interacting torus.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
