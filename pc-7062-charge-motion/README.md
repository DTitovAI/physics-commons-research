# PC-7062 · Uniform Local-TQO from finite bond tests

Denis Titov · Independent researcher

Proposed full answer to the [request for sufficient conditions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7062) motivated by [Michalakis and Zwolak, concluding question 3](https://arxiv.org/abs/1109.1588). A two-dimensional noncommuting family with toric-code ground space has support-independent error at most $8\lambda^{2(\ell-6)}$ for buffer $\ell$, with a matching exponent. Any positive transverse strength works in this family. At zero strength the ground space and gap bound persist but uniform decay fails.

[Proof](proof.md) · [Literature and internal challenges](review.md) · [Work log](log.md)

The tests use local kernels, occupation comparison, exclusion and commutation. Separate parity products protect the full exponent. This is a sufficient criterion and an exact transition within an example family. The computations check finite matrices and string amplitudes only.

## Reproduction

From this directory with Python 3 and NumPy run `python3 -IB check.py` and compare with [checks.txt](checks.txt). The [script](check.py) has no network dependency. With the Lean and Mathlib environment active run `lake env lean Bounds.lean`. The [source](Bounds.lean) and [report](lean-report.txt) concern scalar lemmas. The full mathematical argument is written and requires independent review. There is no problem-specific checking program listed on the card.

[Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS)

The UTC record includes public-source checks, selected mathematical checkpoints, draft file contents as written, verification commands and outputs. Some search topics and steps are summarized at review time. It is a selection of technical actions. Use the final files for the claims. Codex assisted with research, proof development, computations and drafting.
