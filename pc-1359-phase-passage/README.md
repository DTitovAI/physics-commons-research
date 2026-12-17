# When passage and relaxation have different orders

Denis Titov · Independent researcher · [PC-1359](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1359)

Proposed full written answer for the requested choice of model, passage criterion and distance. An unconditioned Gibbs preparation crosses from a high-energy to a low-energy phase. Entry is stochastic, with a possible atom at time zero. We compare the mean first-entry time and late distance to the final Gibbs law.

- [Proof](proof.md), Section 2 gives a pairwise necessary and sufficient spectral test for every finite reversible chain, an order-preserving sufficient condition and an affine criterion for a whole simplex of preparations.
- Sections 3–4 give a family with a first-order equilibrium transition. For any finite set of temperatures, the eventual distance order can be prescribed while retaining all the same temperature-indexed first-entry laws, equilibrium law and slow rate. Each ranking uses one common bath for all preparations. The landing split varies between models.
- Section 5 gives one fixed model with both agreement and disagreement. The middle preparation has a very small, strictly nonzero slow amplitude. The interpolation construction includes a separate exact zero.
- [Prior results and stress tests](review.md) describe the distinctions from existing spectral and first-passage results.

## Reproduction

Run `python3 -IB check.py` with Python 3.9 or later. No packages are needed. The checks use rational arithmetic and print rounded illustrations in [checks.txt](checks.txt). No simulation or tolerance is used to infer an ordering. In a Lean project with Mathlib, run `lake env lean Bounds.lean`. [Lean report](lean-report.txt) covers auxiliary scalar identities and inequalities only. The proof is written mathematics. No official checking program is listed for this expert-review problem.

[Development log](log.md) · [Selected technical record](trace.jsonl) · [File digests](SHA256SUMS)

The record contains selected technical actions with UTC timestamps, including mathematical tests, source metadata, draft files and program results. Search topics are summaries recorded during review. It is a technical extract, not a complete session export. OpenAI Codex assisted in developing the argument, checking sources, programming, testing and writing.
