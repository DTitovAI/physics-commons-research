# Selected development log, 2026-12-19 UTC

The accompanying trace.jsonl contains selected timestamps, successive technical files, verification commands, numerical observations and negative controls. It is a technical selection. It excludes personal data, machine-specific paths and the gated package. Some exploratory commands, file edits and outputs are omitted.

- 21:42. Set the target from the face vector in the official task. Pair equal qubits and seek a three-letter expansion.
- 21:49. The exploratory small.py looked at a three-letter support problem and a simultaneous-shift ansatz. It found no candidate in 637 and 539884 pruned trials. The negative observations were used only to redirect the search.
- 21:50–21:51. Use the annihilator bound to enumerate six-word projections. The size-nine and size-ten four-site dictionaries contain 675 and 204363 supports. Running enumerate9.py lowered the best lift from 18 to 17, 16 and then 15 terms. Five matching coefficients suffice. The first ten-qubit construction was verified at L2.
- 21:52–21:54. Inspect the weights of the fifteen words in Fourier coordinates. Two classes of six words aligned by a translation. The resulting lift merged six terms. The next translation-only tests gave 45 and 72 terms and did not lower the exponent. The full twelve-qubit witness passed at L3. A separate arithmetic check tested both identities.
- 21:54–21:59. Recheck equality through four-site supports using coefficient masks in bounds.py. Six is the maximum multiplicity of a phase-compatible match at the next site. Check the stabilizer plane in plane.py. The local official run returned L3. The two copies with one state removed were rejected separately.
- 22:00. Freeze the upper-bound witnesses and base proof. Compare only titles and administrative metadata for attribution. The overlap with the earlier announced minima precludes claiming those numbers as new.
- 22:01–22:03. Reuse the equality census to determine the symmetry orbit. The idea of testing an isolated solution under small perturbations also arose in the concurrent sphere work. Here the tests use rank on weight-one tangent columns and divisibility of minors. Run rigidity.py. The equality supports form one orbit of size 2430. Test conjugated coefficients as a deliberate failure.

Exact reproduction commands and the scope of each result are in README.md. The benchmark verdict verifies upper bounds only.
