# Verification record, 10 December 2026

Read the public existence question and its listed progress papers. The single-measurement constructions of Aaronson et al. and the sequential obstruction in Ruebeck et al. are credited in the proof. A separate comparison identifies the extra conditioning assumption in Tezzin et al.

Derived the common-mass recursion and checked its normalization at every history. Applied the recursion to neighborhoods of preparations and integrated over anchors. For the qutrit example, exact projections test the branch that separates the two posteriors perfectly, the optimal discrimination measurement, and the optional reset after a rank-one outcome.

Ran the [Python verifier](verify.py) with Python 3.12.14, NumPy 2.3.5 and SymPy 1.14.0. The independent Kraus-product calculation agreed with the hidden-path probabilities to within $1.67\times10^{-16}$ on 480 leaves for each of two inputs. Four nearby preparations gave 128 additional input/leaf comparisons. A local Lean 4.35.0 run checked eight scalar allocation and propagation lemmas. The proof of the matrix contraction and the existence theorem remain written arguments. [Python output](verification.json) · [Lean output](lean-check.txt)
