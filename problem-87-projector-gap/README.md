# Problem 87 · Spin-2 projector-chain gap

[The written proof](proof.md) proves a uniform lower bound of 1609/6150 at the projector endpoint, and gives a separate first-order statement about the degenerate ground band. All sufficiently long even rings are covered. The question at a fixed positive interpolation parameter remains open.

Python 3.12 and NumPy were used. From this directory run

~~~sh
python3 verify.py --integer-only
python3 crosscheck.py
~~~

The first command proposes seven-site trial subspaces using a floating-point eigensolver and certifies them by integer residuals, singular-value estimates and an exact count of the zero modes. This run computes its Gram matrices using integer arithmetic. The alternate default uses classical floating-point dot products in the exactly representable integer range. The proposed bases are regenerated, so another eigensolver may produce different conservative residual bounds. For the published ring bound it suffices for all four certified sectors to exceed or equal 4.718 with a total of 7511 columns. A run with a smaller certified bound should report the value it actually verifies. [Recorded sector bounds](verification.json)

The second command checks all 625 matrix entries of the quartic bond projector and the two trial energies at lengths 4, 6 and 8 directly with rational arithmetic. It rebuilds both transfer matrices of the high-spin state and compares the resulting ring traces. [Exact checks](crosscheck.json)

[Three supporting lemmas](GapAlgebra.lean) compile with Lean 4.35.0 and its matching Mathlib. Our written proof does not include a complete Lean theorem for the official program. Its local run on the package at t=0 returned 0 at format validation. [Official output](check_output.txt) · [Source trace](trace/sources.jsonl) · [Verification trace](trace/verification.jsonl)
