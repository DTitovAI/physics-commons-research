# Development record for PC-90344

## 2026-12-18 UTC

* Read the proposal and matched the risk question to §9 of the proposing note. Compared the powers, connected tensor and gap estimates with the baseline. A previous mixed-data comparison in [PC-2924](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2924) suggested tracking joint errors. No theorem from that problem enters the bound.
* An entrywise error on the density matrix loses too much when the two residual scales separate. Diagonalizing the two marginals makes the off-diagonal entries of the scaled state data-dependent. Used the redundant product in the rank-one Schur complement to retain the mixed term. Compared the gap by its relative sensitivity to the off-diagonal and by absolute perturbation.
* Checked the literature and the stated lower examples. Replaced a preliminary generic matrix-pencil argument away from the product corner by a determinant-one local filter. Checked the signs of both marginal constraints and the endpoint choices when different entries have different maximizers.
* Ran five degenerate inputs, 1,800 complex pairs, six two-scale examples and 4,000 gap tests. Removing a conjugation changed the product identity on 749 first endpoints at the specified threshold. Compiled the auxiliary rational inequalities in Lean.

## 2026-12-19 UTC

Reviewed the smaller-scale branch, the calibration counts, the scope of the converse and the relation to prior work. Saved the diagnostic output and prepared the written claim for independent review.

[Technical record](trace.jsonl) is a selection of dated research checkpoints, retrieval metadata, written file versions, commands and test outputs. Times are in UTC. Some mathematical work and search activity are grouped at recording time. It omits preliminary topic selection and does not reconstruct every exploration. Local paths are omitted where applicable. Intermediate files are superseded by their final versions. No external assessment is included.
