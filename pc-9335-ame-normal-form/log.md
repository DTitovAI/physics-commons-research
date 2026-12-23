# PC-9335 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T12:58:37Z · specification. Use the canonical representative branch of PC-9335 on four labelled sites. Prior issue 2924 treats an affine phase family explicitly and effective existence in general. Seek a transversal with exact finite identifications on the entire locus including nongeneric points. Bulk catalogue and prior submission texts omitted. See the public links.
- 2026-12-23T12:59:34Z · derivation. The AME pair marginals give an isometric orbit derivative in phase and four traceless generators. Select a largest coordinate minor. Its inverse norm is at most sqrt(1+k(r-k)). Local inversion gives a universal grid of transverse slices. Use the ordinary polynomial group equations and discard singular fibres by a reciprocal Jacobian. Test whether sparse real examples already meet a zero slice.
- 2026-12-23T13:00:13Z · diagnostics. Verified the six marginal equalities for the order-four affine example and Pandya Table I over the quadratic ring after clearing normalization. Tangents restricted to zero coordinates already have ranks 61 and 141 modulo 1009. Removed an entry and duplicated a local direction as separate negative controls.
- 2026-12-23T13:00:28Z · derivation. The square system may have remote positive-dimensional components. Replace a saturation or elimination step by a diagonal deformation and give a finite coordinate-root algorithm with explicit sizes.
- 2026-12-23T13:01:17Z · proof. Derived explicit real slice domains, coefficient extraction in a deformed square system, and a bound on the number of regular records in each orbit.
- 2026-12-23T13:07:10Z · review. Checked real versus complex group equations, phase redundancy, singular fibres, completeness of the regular-root filter and prior scope. The finite examples certify chart hits only.
- 2026-12-23T13:08:09Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, four-qudit classification, AME(4,d), multi-unitary, 2-unitary and paper identifiers. Issue 3592 asks about cardinality and 4095 contains an incidental reference. Issue 2924 is the directly relevant previous submission. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

The slice must remain regular after rounding the target coordinates. Check the derivative at the hit and continue only real regular roots. Verify the two example supports directly.

Final reproduction in this folder used Python 3.9.6 standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact checks on 16-term and 60-term examples give ranks 61 and 141 on zero coordinates, with duplicate-column and missing-entry controls.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
