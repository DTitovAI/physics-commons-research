# Technical development · 2026-12-21 UTC

The selected chronological data in [trace.jsonl](trace.jsonl) include public source checks, mathematical checkpoints, intermediate file snapshots and reproducibility runs with output. Timestamps of explanatory entries are recording times. This is a partial technical record. It excludes previous sessions, some exploratory calculations, searches and edits. The submitted text is in [submission/proof.md](submission/proof.md).

* The starting point was the gap in [#2833](https://github.com/OpenRSI-Foundation/physics-commons/issues/2833). Its three-site test already handles a vanishing local vector. The previous four-tensor sign test required an equality classification.
* The determinant on two sites extends to an orientation of a high odd-order principal direction. On the next even order its dependence on the conditioning direction defines a sphere map. The sign of the degree regenerates the scalar test. This gives the sharp bound on the entire top layer.
* Parity averaging isolates that layer. Trying to charge all lower layers to individual orientation defects did not give an exact finite-size bound. Counting omissions across sites instead gives the explicit recurrence.
* A second induction starts from a single qubit and changes the coefficient of the omission term after order eight. It proves the same leading constant with weaker finite endpoints. The numerical checks distinguish the two initializations.
