# Local projector stability and revival errors from a few tower levels

Denis Titov · Independent researcher · [PC-3779](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3779)

Proposed full written answer to the question asking for conditions and size-dependent bounds. The results give sufficient hypotheses with a two-sided quantitative test on the symmetric reference family. They make no universal inverse claim for arbitrary approximate scars.

- [Proof](proof.md), Sections 1–5. An integrated coherent-product variance with a separate mean penalty controls the optimal root sum of squared incident leakage costs within volume-independent factors. One can keep the reference unchanged. Both factors have bounded support and the coefficients remain bounded. The individual products are one-sided. Requiring Hermitian corrections would be stronger and can fail.
- [Section 6](proof.md). The connected Gram matrix along the ideal orbit bounds the fidelity loss. Summable normalized correlations give linear volume dependence of the small-loss bound instead of quadratic. Exact examples distinguish the exponents at identical one-term leakages.
- [Section 7](proof.md). For interactions involving at most $k$ qubits at once, test the energy variances on any $2k+1$ Dicke levels. At zero variance this forces the full tower and affine energies if one pair has no common interaction. With errors, separated filling fractions suffice and inferring the energies can cost a sharp factor of $\sqrt N$ in operator norm.
- [Prior work and stress tests](review.md). The exact symmetric annihilator itself has prior art. The quantitative stability, sparse-data conclusions and revival analysis are the proposed contribution.

## Reproduction

Run `python3 -IB check.py` with NumPy installed, without assertion suppression. Compare with [checks.txt](checks.txt). The rank and interpolation checks are exact integer or rational calculations. The matrix identities, current and revival examples also use floating point. In a Lean project with Mathlib, run `lake env lean Bounds.lean`. [Lean report](lean-report.txt) covers scalar inequalities and identities only. The proof is written mathematics. There is no official checker listed for this expert-review problem.

[Development log](log.md) · [Selected technical record](trace.jsonl) · [File digests](SHA256SUMS)

The record contains selected technical actions with UTC timestamps, including mathematical tests, source metadata, draft files and program results. Search topics are summaries recorded during review. It is a technical extract, not a complete session export. OpenAI Codex assisted in developing the argument, checking sources, programming, testing and writing.
