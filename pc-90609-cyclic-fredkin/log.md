# PC-90609 · Technical log

## Work on 22 December 2026 UTC

- 2026-12-22T20:38:29Z · selection. PC-90609. Read the founding statement, prior art section and proposal 4601, with no separate submissions identified by number or Fredkin search in the 20:37:04 UTC snapshot. Test cyclic matched-pair deletion. Even rings may retain a two-valued offset, especially when reduction erases all letters. Need completeness for marked words as well.
- 2026-12-22T20:41:55Z · outline. Checked Srinivasan, Kundu and Balram Section IV, Movassagh Eq. (8), Pronko Theorem 1 and Salberger-Korepin Section 2.4.1. Extend matched-pair deletion with a retained site offset.
- 2026-12-22T20:44:21Z · graph. Construct the numbered move graph directly and compare labels in both directions. Test two deletion orders and propagate all mismatch marks.
- 2026-12-22T20:45:07Z · proof. Lifting the reduction physically keeps parity. A mismatch can be hidden by blocks. For s=2 N=4 there are 16 unmarked words killed by connectivity. Graph comparison passed for 444864 words.
- 2026-12-22T20:49:48Z · all-sectors. Added a matrix-trace count before the mismatch constraint. Checked it against the graph independently of the count of the kernel and obtained identical output.
- 2026-12-22T20:52:51Z · review. Alternative proof of packing by nested intervals and examples breaking naive labels. Checked full count 150 and killed count 108 at N=4, s=2.
- 2026-12-22T20:54:07Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, periodic colored Fredkin, connected classes, ground-state degeneracy, cyclic reduction, MacMahon necklaces and the cited arXiv identifiers. The related [Motzkin gap proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3827) and [Motzkin sector result](https://github.com/OpenRSI-Foundation/physics-commons/issues/5195) use a model with a flat step. A [charge-winding submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/5057) references Fredkin in a different setting. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Forgetting parity, quotienting every translate and checking only the initial vertex for a mismatch all fail. The review supplies witnesses and a second derivation of packing using nested intervals.

Final reproduction commands in this folder, with Python 3.9.6 and the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

All 444,864 numbered words in the tests passed. The move graph was built separately from the reduction. For s = 1, 2, 3, 4 the respective length ranges are 3–10, 3–9, 3–6, 3–5. Both directions of label equivalence, survival, two deletion orders, the total component count and the kernel dimension were checked.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
