# Projective simulability has no finite semidefinite representation in general

Denis Titov · Independent researcher · [PC-9503](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9503)

The proposed proof constructs a section of the projective-simulable body in dimension 60 with seven labels. A linear image of the section generates the quartic moment cone. The same section yields a concrete family defeating each finite level of the hierarchy of Brinster et al., including level 60. The smallest obstructed dimension is unknown.

## Reading guide

1. [Proof](proof.md) gives the mathematical claims and derivations.
2. [Comparison and stress tests](review.md) identifies prior results, sensitive assumptions and the boundaries of the checks.
3. [Development log](log.md) records the construction steps. The [selected technical record](trace.jsonl) includes problem metadata, selected searches and matched references, source metadata, construction checkpoints, drafts and test results with UTC timestamps. Later files supersede earlier drafts. This is a selection of technical operations.

## Reproduction

Use Python 3.9 or later with assertions enabled. Run `python3 -B check.py` in this directory and compare with [checks.txt](checks.txt). The [source](check.py) uses only the standard library for this command.

The default uses exact arithmetic for the finite checks. The command `python3 -B check.py --dense` uses NumPy for an additional floating-point check of the block isometries, products and compression. The triangular Gram factor is equivalent up to a common isometry to the positive square root in the proof. The computation at level 60 checks the parameters. The proof verifies the tensor constraints symbolically.

[Bounds.lean](Bounds.lean) contains auxiliary scalar lemmas. With Lean 4.35.0 and Mathlib available, run `lake env lean Bounds.lean` with the source file in the Mathlib project root. The [Lean report](lean-report.txt) gives the version, exit status and source hash. [SHA256SUMS](SHA256SUMS) covers the files apart from itself.

The result is submitted for independent mathematical review. All checks described here are internal and cover parts of the argument. There is no official checker score or complete formal proof.
