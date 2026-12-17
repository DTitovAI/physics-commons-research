# Equal complex spacings, different local relaxation

Denis Titov · Independent researcher

[PC-5710](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5710) · [Proof](proof.md) · [Sources and stress tests](review.md) · [Log](log.md) · [Selected technical record](trace.jsonl)

**Partial result for independent review.** The entire complex spectrum of an interacting qutrit chain, including cyclic symmetry sectors, stays fixed as the copying probability varies. At the same physical rates, a one-site connected stationary correlation can decay uniformly exponentially or retain a strictly positive limit at times proportional to $\sqrt n$. The population spectrum can be simple and complex throughout. A first-passage calculation gives the profile and a crossover criterion under changes in the drive and dissipation.

The general estimates incorporate left and right projections, the edge weights and pair spacings. The example does not establish a classification within random-matrix universality classes. Its population dynamics are directed and classical, with an interacting Hamiltonian on the full quantum system.

## Reproduction

* Run `python3 -B check.py` with NumPy. Tested with NumPy 2.3.5. See [checks.txt](checks.txt) for full small-system spectral checks, the recursion, a seeded backward-path simulation and a negative control. The large-chain runs compute correlations from the closed equations. Spacing ratios are evaluated in one specified charge block. Numerical results can vary slightly with libraries.
* In a Lean 4.35.0 environment with matching Mathlib run `lake env lean Bounds.lean`. See [Bounds.lean](Bounds.lean) and [lean-report.txt](lean-report.txt) for scalar steps. The spectral and probability proofs are written arguments.
* Verify the files with `shasum -a 256 -c SHA256SUMS`. There is no official checking program for the card.

Developed with OpenAI Codex. The record is a selection of technical events with UTC timestamps. Search outputs are restricted to identifiers matching the source comparison. The final text supersedes intermediate versions.
