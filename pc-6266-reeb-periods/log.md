# Development and checks

* Read the public card, the forward theorem, and the later formulation in Section 1.2.3. Compared the November paper, whose Theorem A takes finiteness as a premise.
* Separated the rational ordering from the characteristic-two subdivision argument. A single anchor and odd iterates give bounded discrepancy without assuming a finite prime list.
* Tried a dyadic family of alternating primes. It defeats good-action counting by itself. The mod-two argument only needs a uniform killing shift. Exactness at the central level forces other levels, strictly excluding equality. Averaging iterates of that level bounds all commensurable families.
* For the remaining classes used the maximum period in each finite class. The geometric sum at half its inverse isolates a coefficient of constant size. The finite Bessel bound then suffices.
* Rechecked integral coefficients, the grading of the connecting map, simultaneous actions, the sign and normalization in integration by parts, tails before averaging, and the failure of a uniform truncation argument at near-coincident frequencies.
* The Python diagnostics use rational residues with exact hits removed, a finite ellipsoid calculation, one all-alternating arithmetic model, a dyadic stress case and direct double counts. The Lean file checks seven auxiliary algebraic implications. The first import failed in the local library, replaced by the available real-analysis module. None of these computations certifies Floer theory.

OpenAI Codex assisted the derivation, literature comparison, drafting and testing. [trace.jsonl](trace.jsonl) is a selected technical record of sources, design notes, file writes and checks in UTC. Entries for earlier versions are retained as development history. Personal details and local paths are redacted where applicable. The final files are identified in [SHA256SUMS](SHA256SUMS).
