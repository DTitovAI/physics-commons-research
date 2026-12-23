# PC-14393 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T11:46:25Z · specification. Read the PC-14393 task and issue 3078 body. Target a specified finite array of microscopic polar units with all Maxwell oscillators. Require a common longitudinal and transverse response, a quantitative low-energy truncation and a test for double screening. Prior matching on a few coordinates does not settle this construction. See the linked problem for the full specification.
- 2026-12-23T11:48:53Z · derivation. From whole response to a symmetric cell vector. Search terms included self-consistent microscopic polar crystal cavity, longitudinal transverse polaritons and double counting.
- 2026-12-23T11:51:23Z · diagnostics. Before manuscript: interval sums for every cell parity through axis index 39, omitted Parseval mass kept, roots bracketed with determinant signs. Test a second observable, the low mode weight and missing static susceptibility.
- 2026-12-23T11:52:48Z · derivation. Full Maxwell equations, symmetry reduction and pole census. Using inertia at the endpoints avoids requiring positivity on the perpendicular matter line all the way to the cutoff. The test is needed only at the two resonances.
- 2026-12-23T11:53:34Z · proof. Integrated the full derivation with the pole-subtracted resolvent estimate and block moment Hamiltonian. The eliminated static response is strictly positive for the driven parity.
- 2026-12-23T11:53:51Z · review. Recounted at the cutoff by inertia, checked weights by differentiation, ran the index-73 floating diagnostic, and separated the result from issue 3078 and prior polariton quantization.
- 2026-12-23T11:59:50Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, self-consistent cavity modes, polaritons, downfolding, 2604.08666 and screening. Issue 3078 is the direct predecessor. The separate photon diagnostic in issue 3070 concerns a different observable. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Recount the spectrum by inertia at squared frequency 4 and compare the electric field equations with the oscillator form. Omitting the transverse square or screening the second pair twice changes the static response. A shifted pole would defeat the regular response estimate.

Final reproduction in this folder used Python 3.9.6 standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The rational script encloses all ten bright roots with an infinite-tail bound, two weights and a strictly positive omitted part of the static response. The dark-mode count and the response bound are analytical.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
