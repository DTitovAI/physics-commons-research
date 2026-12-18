# PC-90331 · Dyadic AME contractions

Denis Titov · Independent researcher

[Written proof](proof.md) · [Comparison and internal checks](review.md) · [Development notes](log.md)

The proposed dyadic exponent holds for phased additive arrays on all finite abelian alphabets and their local unitary images. Over binary vector spaces the commutator gives a quantitative penalty. For constant phases, the bound is attained at any dyadic index at least four exactly when the normalized slopes commute. For unrestricted complex five-party AME states the exponent $2n^4-3n^2+4n-3$ improves the [proposal](https://github.com/DelicateNorman/dyadic-perfect-tensors/blob/f39ce2b9912f7ddd835384e3baa3f63ffddd88cb/proof.md) at every dyadic $n\ge8$. It is optimal for the stated order method with contiguous sheets. The unrestricted [PC question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90331) is open.

Run `python3 -I check.py` with the standard library and compare [checks.txt](checks.txt). This constructs the orders, computes binary ranks from the translated equations, counts odd-characteristic examples, and checks the outer ordering invariant over all prefixes through size four. To check the [auxiliary Lean identities](Bounds.lean), run `lake env lean /path/to/Bounds.lean` in a Mathlib installation for Lean 4.35.0. [Saved report](lean-report.txt). No official checking program was provided. The complete theorems need independent review.
