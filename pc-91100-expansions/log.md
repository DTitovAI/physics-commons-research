# Work log · PC-91100

[PC-91100 · Density correlations in a finite-range fermion chain](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91100)

## Comparison

The published negative answer and the restriction on one-cell gaps in the later lower bound determine the comparison. The case to test was moving all the mass into wider gaps, without pairing the shifted ends.

## Proof checks

The unstructured self-overlap estimate costs order p^(-3), too much for the target. Subtracting observations a quarter cell apart first excludes long strips in the small-error regime. Then a separate reference interval controls the baseline and the negative-part estimate supplies the cubic cost. Reflection changes the jump vector at two exceptional indices. The proof retains these entries.

To attain the order in the restricted pool, a count of four-bit windows replaces any independence assumption. The test script compares two integer overlap computations, includes both choices of exceptional sign and concentrated shifts, then checks the four-bit identity. The earlier sparse selection argument is credited in the proof.

## Reproduction

Run `python3 -B check.py` in this folder. The script uses the Python standard library with assertions enabled. The final recorded output is [check.txt](check.txt). The arguments for general parameters are in [proof.md](proof.md).

## Technical record

Selected technical events with UTC timestamps, source comparisons, proof drafts, check inputs and outputs. This is a partial research record. It does not include every search or tool call. See [trace.jsonl](trace.jsonl). Drafts are intermediate versions. Times below are UTC. The early catalog search and the comparisons use selected fields of the saved survey reports.

- 2027-01-01T11:37:50Z · catalog and initial issue scan
- 2027-01-01T11:40:40+00:00 · source comparison
- 2027-01-01T11:40:40+00:00 · source comparison
- 2027-01-01T11:40:40+00:00 · research note
- 2027-01-01T11:42:53Z · comparison with the public catalog and issue bodies
- 2027-01-01T11:43:03+00:00 · source input check.py
- 2027-01-01T11:43:11+00:00 · execution check.py · exit 0
- 2027-01-01T11:43:52+00:00 · research note
- 2027-01-01T11:44:40+00:00 · research note
- 2027-01-01T11:45:41+00:00 · draft proof.md
- 2027-01-01T11:47:47+00:00 · draft proof.md
- 2027-01-01T11:47:47+00:00 · source input check.py
- 2027-01-01T11:47:55+00:00 · execution check.py · exit 0
- 2027-01-01T11:50:06Z · comparison with the public catalog and issue bodies
