# Work log · PC-9655

26 December 2026, UTC. See trace.jsonl for selected timestamps, search terms, downloads, intermediate formulas, code versions and runs.

1. Read the fixed-setting requirement and compared the composition question in Dowker, Henson and Wallden to the branching and four-corners discussion in the two Multi-DAC releases. A direct use of branching constraints or tensor powers of a chosen one-copy matrix would impose extra assumptions.
2. Sought a way to substitute compatible slots in mixed tensors. Permuting the outcome alphabets bounds the incompatible square by a positive sum with known compatible evaluation. Added exchangeable groups of extra copies and averaged the coefficient representing a compatible tensor. The error is bounded in terms of the number of extra copies, even for zero probability outcomes.
3. Used a separating tensor to correlate the signs of randomized selectors on different words. The remaining diagonal correction and the growing term expand with common nonnegative unknowns. Compared their coefficients separately. Obtained an explicit finite contradiction conditional on a negative spanned test.
4. Derived the interval test by conditioning on Bob's outcomes. Ran python3 -I -B check.py. The first selector test incorrectly used coefficient coordinates in place of values in the sign basis. Corrected the implementation and reran. The two evaluations agree at 130. All 256 entries of the orbit sum agree and all coefficients in the example at k = 17 have the required sign.
5. Tried to cover all scenarios with bounded-size tests. The degree bound instead gives examples for every finite cutoff, by using larger sign matrices. Added the cases of 8 and 128 settings to the check and reran. The unrestricted all-orders inclusion remains open.

This record is selective. It includes superseded technical steps and omits some commands, edits and intermediate outputs. Local identifiers are removed. The computations are internal tests.
