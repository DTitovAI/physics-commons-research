# An arbitrary-gap procedure for the KCBS measurement-order constant

Denis Titov · Independent researcher

Proposed full written answer to [PC-90247](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90247) via its characterization option. The [proof](proof.md) replaces an arbitrary rank by a common finite dimension at any prescribed relative loss. A shared-edge extension and slowly varying cutoff preserve the witness and bound each commutator score multiplicatively, even at zero. Exact finite real decisions then give a bracket of any positive rational width.

The dimension grows far too quickly for a practical high-precision evaluation. A separate five-vector bound gives $C_*\le5(\sqrt5-1)/2$, improving the proposed upper bound 6 in [#2448](https://github.com/OpenRSI-Foundation/physics-commons/issues/2448). The [background and internal review](review.md) link the cyclic comparison, prior upper estimate, earlier rank results and real algebraic method.

The reduced words and weight budgets are tested exactly. The cyclic example and sparse band tests are floating-point diagnostics.

## Reproduction

Run `python3 -IB check.py` with NumPy installed and compare with [checks.txt](checks.txt). Leave assertions enabled. Run `lake env lean Bounds.lean` in a Lean 4.35.0 project with Mathlib. The [Lean report](lean-report.txt) concerns auxiliary scalar lemmas only. This is an expert-review problem without a listed official checker. No independent validation is claimed.

[Development log](log.md) · [Selected technical record, UTC](trace.jsonl) · [Digests](SHA256SUMS). The record includes technical notes, selected searches and source checks, successive drafts and verification events. Some mathematical development and search steps are summarized. Dates on entries are recording or completion times.
