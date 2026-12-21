# Technical summary · PC-5967

21 December 2026 · UTC · OpenAI Codex · internal derivation and checks

* Start from the phase-only emitter in #338. Check the spin byproduct and model both noisy Bell labels. Inspect the normalizer partitions of the five-qubit code.
* Test a common hidden Pauli and isolate a choice of frames that cancels it through a linear syndrome decision. Verify the resulting function on every input word. Derive independence from increments in the uniform case and condition on redraws in the general case.
* Count compatible words for each possible number of retained transitions. Compare all local frames and reduce wire orders by testing stabilizer automorphisms. Compare the simultaneous upper counts with one fixed recovery.
* Check the isotropic outer recursion by weight counts and test the linear, single-error and maximum-likelihood rules by exact one-block probability calculations.

The [technical record](trace.jsonl) contains selected UTC events, reference receipts, mathematical statements, drafts, verification code and output. Each timestamp records the event or snapshot, not the start of the associated calculation. It omits earlier sessions, some searches, intermediate calculations, edits and other unselected actions. This is a partial technical record. The controlling version is [submission/proof.md](submission/proof.md).

The [comparison](review.md) distinguishes the new statements from earlier submissions. No exhaustive literature search, proof-assistant certification, independent referee verdict or experiment is claimed.
