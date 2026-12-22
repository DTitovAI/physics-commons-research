# Development log · PC-15141

22 December 2026. Times in the [selected technical record](trace.jsonl) are UTC recording times. This log summarizes the work on this contribution.

1. Compared the universal question with [#4284](https://github.com/OpenRSI-Foundation/physics-commons/issues/4284). The obstruction needed for weak ETH is a fraction of the shell, beyond one atypical eigenvector. Looked for a pair of energy groups with separated means.
2. Held the interacting finite core fixed and used an offset in the large group of free oscillators to place the excitation density exactly relative to the ground. Replaced a common frequency by odd multiples of a small spacing to match a prescribed empirical distribution and track parity. Reduced the auxiliary occupations to 1 and 2. This prevents any mixed tag configuration from satisfying the offset identity.
3. Used a trace expansion with bounded spin insertions to keep the contrast uniform as the core grows. Proved a shifted count ratio by tilting the occupation numbers. The high-energy tail requires a summable bound because finite-stage genericity alone gives no uniform energy gap.
4. Separated the two contributions before the perturbation. Kept spectral ranks and normalized traces on disjoint intervals. Checked the displacement of the scalar coupling and the possible parity sign. The diagonal limit is taken after each finite-stage estimate.
5. Checked the count on finite auxiliary examples. Reduced the small-matrix test amplitude to meet the preset norm bound at both cutoffs. Compared with deliberately incorrect occupation multiplicities. See [internal audit](review.md) for the proof checks and limitations.

The technical record contains timed construction notes, selected source checks, draft file snapshots, finite test refinements and outputs. Earlier drafts are superseded by the final files. The selection omits some searches, edits, command outputs and prior sessions. It is not an exhaustive session export.
