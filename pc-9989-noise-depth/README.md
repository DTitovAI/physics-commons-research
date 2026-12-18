# PC-9989 · Exact entanglement death depends on spatial dimension

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9989) · [Proof](proof.md) · [Sources and internal review](review.md)

Proposed full negative answer, with three separate conclusions.

1. With independent depolarization at strength 3/50, nearest-neighbour two-qubit unitaries on a square lattice can leave entanglement at every depth from two onwards. There is noise after the last gate. The key is an exact count of the noise on a branching Pauli word, followed by pairwise decoding.
2. On a line or ring, full separability always holds beyond some depth depending only on the positive noise strength. The proof uses a signed Pauli reconstruction and summability over connected subsets.
3. At this fixed noise strength on square grids the worst-case depth grows linearly with the number of qubits for exact full separability, and logarithmically for any fixed positive trace-distance tolerance below one. No optimal noise threshold is asserted.

## Reproduction

Run `python3 -B check.py` with Python 3.9 or later, assertions enabled. The standard-library [script](check.py) checks the local algebra, exact small examples, rational comparisons, and routing. [Saved output](checks.txt) includes an illustrative floating-point estimate in the one-dimensional proof. The optional `python3 -B check.py --dense` requires NumPy and runs an independent eight-qubit density-matrix calculation. Its output is in the technical record.

Run `lake env lean Bounds.lean` in a Lean 4.35.0 project with Mathlib. [Lean](Bounds.lean) checks auxiliary scalar steps only. See the [report](lean-report.txt). The arguments establishing the circuit, the separable representation and both depth laws are written mathematics. Independent mathematical review is requested.

[Development log](log.md) · [Selected technical inputs and outputs in UTC](trace.jsonl) · [SHA-256 checksums](SHA256SUMS)

The record contains selected public source queries and matches, article retrieval metadata, checkpoints, evolving files and verification commands with results. Earlier drafts and unsuccessful checks document revisions. The files linked above give the final claims.
