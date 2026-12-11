# Reversible classical control of a quantum state

The [main proof](proof.md) classifies all joint reversible groups containing a prescribed group of pure classical permutations and all common quantum unitaries for a finite classical register and a complex quantum system. The [unequal-ball supplement](balls.md) gives an alternative connected-group proof of part of [Damböck's earlier stronger result](https://github.com/OpenRSI-Foundation/physics-commons/issues/425).

With Python 3 and NumPy, run **python -B verify.py** from this directory. Exact finite checks enumerate the permutation-invariant binary codes and partitions and all sign-permutation subgroups for two and three labels. Additional tests use the finite simple group of order 60 and integer cross-product matrices. [Program](verify.py) · [Output](verification.json)

In a Lean 4.35.0 Mathlib environment, run **lake env lean /path/to/NoInteraction.lean**. The [file](NoInteraction.lean) proves the two-label subgroup dichotomy for simple groups, the cyclic adjoint step in the supplement and the resulting dimension inequality. [Local Lean record](lean-check.json). The manuscripts give the general classification and geometric proofs. A registered verdict or an independent review of these manuscripts has not been obtained.
