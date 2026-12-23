# PC-1550 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T11:14:25Z · plan. Read the problem and the earlier submission. Set the full-answer criterion, scope, falsification test and stopping condition. The joint planning file was omitted.
- 2026-12-23T11:15:04Z · specification. Read the continuous-aperture card, the roadmap and the finite-port focal construction by Q. Qian. Its point-field metric alone gives no recipe for routing a continuous pupil. Replayed 2995-check.py unchanged. See the linked problem for the full specification.
- 2026-12-23T11:15:24Z · derivation. First analytic construction and proposed falsification controls.
- 2026-12-23T11:17:20Z · grouping. Obtained a full-cap two-radius construction. Restriction to one latitude and the pointwise interpretation both obstruct focal exchange. Next test an independent rigid-patch synthesis.
- 2026-12-23T11:17:47Z · proof. Second construction by signed cyclic frames and a fixed path mesh. Derived the whole-pupil maps, two distinct input pairs and the collimated limit.
- 2026-12-23T11:18:20Z · diagnostics. Ran python3 -I -B check.py with NumPy. Compared independent grids for fields and both sets of incident polarizations. Checked relays, flux, omitted-Jacobian and deleted-path controls.
- 2026-12-23T11:25:04Z · review. Internal falsification review and scope comparison with the original question, pinned predecessor and literature. Analytic claims and finite numerical tests separated.
- 2026-12-23T11:25:41Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, focal Jones, nonparaxial polarization, three-component focal fields and the aperture problem identifier. The solution-text search found Qian #2995. Its archived example program was run locally and matched its recorded output. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

An unweighted pairing fails the moment test. A deleted path breaks the rigid tight-frame identity. The full pupil operator respects transversality and power. Only scalar matrices can act as one fixed pointwise electric-field matrix everywhere for every beam on this aperture.

Final reproduction in this folder used Python 3.12.14 and NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Numerical checks include three apertures, 2,880 groups, two independent pairs of inputs, an off-axis field comparison by a second integration rule, 32 rigid-patch samples and two negative controls.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
