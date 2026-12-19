# Technical development, 19 December 2026 UTC

1. Compared the public problem to the controlled-Clifford theorem and inverse-level examples. Separated control-flip and nonflip Pauli words. Looked for two branches with small individual order and an involutory relative permutation.
2. Used a quarter-turn and a translated inverse quarter-turn. Switched from a square grid to two cyclic tracks. The third address difference is a translation, and the data permutations and phases embed into a finite 2-group.
3. Adapted the trace argument for involutions to the off-diagonal control conjugate. Counting roots before reducing to the field basis supplies a finite alphabet for the full recursion. The one-qubit calculation uses a signed-axis reduction.
4. Found the 16 December preprint by Eriksson. Separated the overlapping results and added the finite table covering all periods. The open two-target question in that preprint prompted a direct exact computation.
5. Generated a Clifford orbit cover with eight diagonal residues. An initial assertion exposed an unhandled exponent four in the last residue. Reduced this exponent to minus one and repeated the entire run. Compared a recursive exclusion method against independent spectral exclusions followed by a depth-five proof for every survivor. Reran with undefined-behavior instrumentation and with optimized C++17 arithmetic. Checked a lower witness using the proposer's script.
6. The timestamped [technical selection](trace.jsonl) contains reference metadata, intermediate technical notes, selected revisions, tests and outputs. It omits exploratory code, some retrievals and intermediate edits. The earlier proof draft predates the priority check and has been superseded.

Prepared with OpenAI Codex for derivation, drafting, computation and internal review.
