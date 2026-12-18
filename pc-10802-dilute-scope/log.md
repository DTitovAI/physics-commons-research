# Development record for PC-10802

## Target and stopping condition

Find a family where the interaction acts on the prepared states, derive a microscopic polynomial time bound for a fixed region and compare to the finite-volume temporal state. Stop if the estimate needs an assumed spacing or the interaction decouples. Test sharpness after establishing the bound.

1. Track the projection on occupation at a site. A local return amplitude does not control a second excitation at any location. Work in the energy representation on the line and sum over the second coordinate before taking a supremum over inputs.
2. First refinement. Allow all fixed finite interaction ranges. Multiply the two tail determinants and hold energy fixed. The product is monic in squared relative hopping. Use this to cover resonances in the contact region, and to estimate the set of momenta of all molecular branches at once. Flux normalization controls the free tail even when a bound level merges into the continuum.
3. Transfer the small-window estimate to time by a band-limited weight. Compare nested commutators only up to a fraction of ring size. A uniform estimate allows a restart from the evolved state and controls the time average at the same finite size.
4. Second refinement. Try to saturate the multiplicity. Put twice the edge potential on the inner sites to cancel the two adjacent resolvents to high order. Check real bound eigenvectors with the correct odd-ring termination. Use coherent addition of the near-stationary phases. Mixing in a localized product state supplies a fixed initial deviation.
5. Test spin-basis block equivalence, scattering normalization, parity signs, centered spectral moments and the slow branch numerically. A deliberate perturbation spoils the cancellation. Verify the maximal multiplicity identity in Lean after fixing an overly broad rewrite and an unavailable tactic. Finite density remains outside the argument.

## Technical record

[Selected entries](trace.jsonl) include public problem identification, selected research searches with matching arXiv links, source identifiers and checksums, mathematical checkpoints, successive file contents and checks, and verification output. Times are UTC. Entries labeled as checkpoints are concise research notes. Technical search entries retain only the matched identifiers among the search results. The record is selective. Drafts are superseded by the final files. The output file and checksum manifest are derived during packaging.

The separate internal review is in [review.md](review.md). No independent verification is claimed.


## Scope review on 18 December 2026 (UTC)

Scope reduced to a partial result for at most two total excitations above the vacuum in (1). No extension to finite density is claimed. Re-ran `python3 -B check.py`. All earlier test output reproduced. No project checking program is specified. The published technical selection below the original submission concerns the original derivation. The additional revision record covers the changes and rerun. This revision supersedes any broader description in the original work log.
