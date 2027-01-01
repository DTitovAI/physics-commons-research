# Work log · PC-90968

[PC-90968 · Mean shadow radius of connected dust aggregates](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90968)

## Comparison

The fixed-gain question already had an affirmative answer. The aims were a denser surface modification and control of the interior without optimizing the lattice translation for large sizes.

## Proof checks

Adjacent removals prevent direct reuse of the isolated-vacancy connectivity argument. A three-color row choice retains two contacts for each replacement. An inward step interrupted by a vacancy has a direct alternative into the connected core. The count is trimmed by protecting a core subtree.

The rational tests enumerate nearby lattice vectors, separate the second ring from the four upper constraints, check pairs of same-color vacancies and bound the area from below in two ways. The finite translation average and the uniform large-radius bound are separate arguments. The latter uses smoothing with thickness T^(-1/3), keeping the count error below surface order.

## Reproduction

Run `python3 -B check.py` in this folder. The script uses the Python standard library with assertions enabled. The final recorded output is [check.txt](check.txt). The arguments for general parameters are in [proof.md](proof.md).

## Technical record

Selected technical events with UTC timestamps, source comparisons, proof drafts, check inputs and outputs. This is a partial research record. It does not include every search or tool call. See [trace.jsonl](trace.jsonl). Drafts are intermediate versions. Times below are UTC. The early catalog search and the comparisons use selected fields of the saved survey reports.

- 2027-01-01T11:37:50Z · catalog and initial issue scan
- 2027-01-01T11:41:43+00:00 · source comparison
- 2027-01-01T11:41:43+00:00 · research note
- 2027-01-01T11:42:53Z · comparison with the public catalog and issue bodies
- 2027-01-01T11:43:52+00:00 · research note
- 2027-01-01T11:44:11+00:00 · source input check.py
- 2027-01-01T11:44:11+00:00 · execution check.py · exit 0
- 2027-01-01T11:46:45+00:00 · draft proof.md
- 2027-01-01T11:47:47+00:00 · research note
- 2027-01-01T11:47:47+00:00 · draft proof.md
- 2027-01-01T11:47:47+00:00 · source input check.py
- 2027-01-01T11:47:47+00:00 · execution check.py · exit 0
- 2027-01-01T11:50:06Z · comparison with the public catalog and issue bodies
