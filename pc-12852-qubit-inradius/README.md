# PC-12852 · Fully separable qubit balls

Denis Titov · Independent researcher · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12852)

[Proof](proof.md) · [Sources and challenges](review.md) · [Log](log.md) · [Technical record](trace.jsonl)

The four-qubit radius is exactly 1/√336 in trace-one Hilbert–Schmidt distance. The proof also improves the general lower radius guarantee, shows strictness above four and specifies an algebraic root for each N. Only the four-site radius is evaluated exactly here among the requested sizes. I request independent review as a partial analytic result.

## Reproduction

Use Python 3.9 or later with a compatible NumPy (tested with Python 3.12 and NumPy 2.3.5). The optional Lean file uses Lean 4.35.0 and matching Mathlib. Run Lean from a configured Mathlib project with the path to the file.

~~~sh
python3 -B check.py
lake env lean Bounds.lean
shasum -a 256 -c SHA256SUMS
~~~

[Python output](checks.txt) and [Lean report](lean-report.txt) cover component checks. The two-site random and physical matrix checks are numerical. The small integer and rational identities, invariant count and one-site grid test use exact operations. Lean covers six scalar steps only. No official program is listed on the card.

The UTC technical selection includes source queries with inspected matches, article identifiers and hashes, intermediate calculations including superseded attempts, proof files and verification records. Exploratory files marked work/ are embedded in the selection. Paths and personal details are removed where needed. The final files take precedence over intermediate versions. This is an AI-assisted proposed result awaiting external review.
