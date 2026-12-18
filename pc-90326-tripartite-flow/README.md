# PC-90326 · Integer tripartite forms in the original labeling

Denis Titov · Independent researcher

[Proof](proof.md) · [Sources and internal review](review.md) · [Development log](log.md) · [Selected technical record](trace.jsonl)

Partial result on [the facet conjecture](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90326). Repeated removal of vertices with pairwise intersecting triple links permits terms of arbitrary order. For residual order at most five and triple incidence at most two, a capacitated flow decides existence. It always succeeds in the stated tree and one-cycle cases. No general conclusion is claimed outside these criteria.

Run `python3 -B check.py` with Python 3.9 or later for the [exact finite tests](checks.txt). The script includes the necessary Table 1 data with attribution. From a Mathlib project with Lean 4.35.0, run `lake env lean Bounds.lean` using the path to [the file](Bounds.lean). [Auxiliary report](lean-report.txt) · [Checksums](SHA256SUMS). Mathematical review of the proofs is requested.
