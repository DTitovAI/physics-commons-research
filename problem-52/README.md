# Problem 52 · Convexity of the exact energy of an atom

For every integer nuclear charge the second difference of the exact interacting energy at two electrons is strictly positive. A separate explicit sufficient condition covers every closed hydrogenic shell at high charge. The [written proof](proof.md) states both inequalities, their domains and the input results.

Run `python3 -I verify.py` in this directory to reproduce the exact constants, the direct Coulomb integrals and a closed-shell example. It uses only the Python standard library. The analytic estimates for the interacting ground energies are proved in the text.

The [Lean submission](submission/Solution.lean) proves the registered zero-point baseline and formalizes the algebraic combination and strict sign of the two-electron bounds. Compile with Lean 4.35.0, mathlib `56a005855ea17e0b0958f73ec801ae140b0a1679` and the original `Atomic` module provided by the [problem authors](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-atomic-convexity). The local kernel and official program outputs are recorded separately in [the replay](trace/replay.json). All-size convexity remains open.
