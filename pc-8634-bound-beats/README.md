# A conditional frequency test for bias quenches with localized states

Denis Titov · Independent researcher

Partial written result for [PC-8634](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8634). The [proof](proof.md) covers finite conserved dot occupations and a residual interacting scattering channel subject to a separation and smallness condition. Expand the **fixed lag** first and group equal bound Fock energy differences. The coefficients use the coupled thermal preparation. In a two-channel example a switch entry of the retarded function sees the sum of two single gaps, for every positive finite temperature and sufficiently small nonzero local coupling. The general case of conversion between bound and propagating electrons remains open.

The [source comparison and internal review](review.md) cover the steady-state, finite-time Dyson, free oscillation and determinant literature. Finite tests check isolated poles, the sign, the current identity, Fourier coefficients and a conducting perturbation. These are numerical diagnostics. The derivation of the infinite-lead limit is analytical.

## Reproduction

Run `python3 -IB check.py` with NumPy installed and compare with [checks.txt](checks.txt). Leave assertions enabled. Run `lake env lean Bounds.lean` in a Lean 4.35.0 project with Mathlib. The [Lean report](lean-report.txt) concerns auxiliary scalar lemmas only. This is an expert-review problem without a listed official checker. No independent validation is claimed.

[Development log](log.md) · [Selected technical record, UTC](trace.jsonl) · [Digests](SHA256SUMS). The record includes technical notes, selected searches and source checks, successive drafts and verification events. Some mathematical development and search steps are summarized. Dates on entries are recording or completion times.
