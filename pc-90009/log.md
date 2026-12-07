# PC-90009 work log · 7 December 2026

- Read the accepted problem proposal #298, the public card and the author's derivation of the scalar benchmark. Searched both closed and open issues and their comments using the number, proposal reference and characteristic phrases. No separate solution was located. Searched the literature on minimum directional amplification and point gaps in stable multiband chains and consulted the linked abstracts. Found related response frameworks, no matching constrained counterexample in this screening.
- Began with the scalar optimizer with a smaller stability parameter. An uncoupled auxiliary mode leaves the failed stability condition in place. Applied a rotation to the output rows of the Hamiltonian, keeping the physical norm unchanged. Derived the two-dimensional spectral condition for each standing wave and a contradiction for every eigenvalue with insufficient damping.
- Checked the determinant and edge cofactor in the original orthonormal basis. Added a rational instance separating the two characteristic roots at 11/20. A direct finite-matrix comparison agrees with the recurrence. See verification.txt and trace/replay.jsonl for the commands and results. The finite examples are diagnostics.
- The new upper bound follows from a family with increasing onsite scales. This does not settle the sharp multiband optimum or a version with bounded onsite terms.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, proof development, code and writing.
