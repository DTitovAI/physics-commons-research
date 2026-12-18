# PC-10067 · Absolute separability from the spectrum

Denis Titov · Independent researcher · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10067)

[Proof](proof.md) · [Comparison and stress tests](review.md) · [Log](log.md) · [Technical record](trace.jsonl)

Candidate complete answer to the specified criterion problem. The table and rounding rule are generated in §§2–5 of the proof. Only exact signs in the input spectrum are needed at evaluation time. General semialgebraicity is known. The tables are very large. Section 7 has simpler approximate linear tests with a rigorous additive uncertainty interval. Equivalence with absolute PPT remains open here.

## Reproduction

Use Python 3.9 or later with SymPy 1.13.3 and mpmath 1.3.0. Use Lean 4.35.0 with matching Mathlib for the optional file. Run Lean from a configured Mathlib project with the file path.

~~~sh
python3 -B check.py
lake env lean Bounds.lean
shasum -a 256 -c SHA256SUMS
~~~

The [Python output](checks.txt) covers small exact tests of individual steps. The [Lean report](lean-report.txt) concerns six scalar lemmas. The script does not expand the full sign family for two qutrits. No official checker is listed.

The UTC technical selection includes source queries with inspected matches, article identifiers and hashes, intermediate calculations, draft files and test results. Paths and personal details are removed where needed. When multiple versions occur, the final files supersede exploratory ones. This is an AI-assisted proposal submitted for independent review.
