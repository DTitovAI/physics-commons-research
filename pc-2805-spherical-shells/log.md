# PC-2805 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T09:00:50Z · specification. Test local changes in CLR cost at the proposed spherical optimizers. Compare second variation in odd modes and the full first-order shell splitting in even modes. Catalogue text omitted. See the linked problem.
- 2026-12-23T09:01:40Z · derivation. Probe the odd harmonic second-order shift in units of the volume penalty by exact Gegenbauer multiplication.
- 2026-12-23T09:02:40Z · recurrence. Signed recurrence from the zonal resolvent. Check the first high even degree separately and account for the resonant source.
- 2026-12-23T09:08:45Z · resonance. Test the junction degree of the even tail. The source there has the favorable strict sign. Exact polynomial multiplication verified 99 dimension and shell pairs, with additional dimension-four controls.
- 2026-12-23T09:09:43Z · closure. Avoid a distributional Green function and separate the weak limit from the possible concentration cost.
- 2026-12-23T09:10:42Z · proof. Full shell matrix, polynomial recurrence with resonance correction, two induction directions and weak-limit argument for unbounded perturbations.
- 2026-12-23T09:11:29Z · diagnostics. Compute every recurrence coefficient with and without resonance independently of the sign induction. Include controls in dimensions three and four.
- 2026-12-23T09:11:44Z · control. A low-dimensional control suggests a strict improvement for each excited shell in dimension three at fixed count. Verify the full matrix lift.
- 2026-12-23T09:13:26Z · partner. Test the neutral fourth dimension by the classical double commutation factorization and identify the tied sixth-dimensional endpoint.
- 2026-12-23T09:14:13Z · extension. Dimension-three lift of the full second-order perturbation and dimension-four factorization. Added finite rational controls and the tied case in dimension six.
- 2026-12-23T09:19:28Z · review. Review shell multiplicity, compactness, the source term, strictness, orbit degeneracy and global limitations.
- 2026-12-23T09:20:10Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, Glaser–Grosse–Martin, Cwikel, Rozenblum, CLR and Lieb–Thirring. Issue #2805 itself is about a different problem, PC-2809. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Tried lower dimensions as controls. One gave the opposite strict sign and another a neutral direction. These led to a matrix lift and an exact equal-cost deformation. Independently tested the coefficient at the first high even degree, where omitting the source gives a false recurrence.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact arithmetic checks 2,808 recurrence identities, including the source, and the sampled strict gap in 99 dimension and shell pairs, with controls in dimensions three and four and 304 common-partner tests.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
