# Research and verification record

Denis Titov (independent researcher), 11 December 2026, with OpenAI Codex.

1. Compared the stated target and the homogeneous bound in issue 502 with the open and closed Physics Commons submissions on Problem 98. The new calculation starts from the twenty-spin bulk used there. [Issue 502](https://github.com/OpenRSI-Foundation/physics-commons/issues/502)
2. Checked how centre coordinates map to physical spin pairs before selecting internal projectors. Detected a mismatch in the earlier auxiliary sensitivity calculation. Recomputed it over all 27 geometric pairs with the correct mapping. Verified all 512 patterns by independently recovering centres from the two physical spin sites. [Correction](corrected-contrast.json) · [Physical reconstruction](orbit-check.json)
3. Used the old low-energy trial subspaces to test the original pair, then all fifteen independent differences. Linear programming proposed fixed rational coefficients for the lower bound and integer trial vectors for the upper bounds. Projection and floating point served only to generate proposals.
4. Expanded the full correction directly into physical Pauli words, checked the translated identity, and reconstructed every bulk block from the pinned parent. All sixteen integer Gram checks passed at 0.615790. [Positive certificate](lower.json) · [Hash reconstruction](reconstruction.json)
5. Reconstructed the upper-bound trials from the independently specified physical matrices. Solved for 57 and 71 nonnegative multipliers exactly and checked the cancellation on the original 27 differences. [Single pair](limit-1.json) · [All pairs](limit-15.json) · [Commands and recorded results](trace/verification.jsonl)

The calculations leave the unrestricted ground state at 0.63 open. The submitted evidence consists of the written proof and the local exact checks.

