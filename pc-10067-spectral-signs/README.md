# PC-10067 · An effective elimination construction and linear spectral cuts for absolute separability

Denis Titov · Independent researcher · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10067)

[Proof](proof.md) · [Comparison and stress tests](review.md) · [Log](log.md) · [Technical record](trace.jsonl)

**Partial result.** This gives a way to generate a spectral sign test. Even for two qutrits the outer matrix in this construction has order greater than $10^{67}$. The requested usable explicit characterization remains open here. [Comparison with general quantifier elimination](comparison.md) gives the common formula, polynomial counts and degree bounds.

The tables and rounding rule in §§2–5 specify how to generate and decode the signs. Semialgebraicity of the spectral set was known. Section 7 gives a separate linear approximation with an additive uncertainty interval. The relationship with absolute PPT in higher dimensions remains unresolved here.

## Reproduction

Use Python 3.9 or later with SymPy 1.13.3 and mpmath 1.3.0. Use Lean 4.35.0 with matching Mathlib for the optional file. Run Lean from a configured Mathlib project with the file path.

~~~sh
python3 -B check.py
python3 -B size_check.py
lake env lean Bounds.lean
shasum -a 256 -c SHA256SUMS
~~~

The [size calculation](size_check.py) and its [output](size_check.txt) check arithmetic for the two-qutrit example and four mask sizes. The [Python output](checks.txt) covers small exact tests of individual steps. The [Lean report](lean-report.txt) concerns six scalar lemmas. The script does not expand the full sign family for two qutrits. No official checker is listed.

The [revision log](log.md#scope-correction) records the comparison and the checks repeated for this correction. The original UTC technical selection includes source queries with inspected matches, article identifiers and hashes, intermediate calculations, draft files and test results. Paths and personal details are removed where needed. When multiple versions occur, the final files supersede exploratory ones. This is an AI-assisted proposal submitted for independent review.
