# Wave capture with arbitrary bounded gaps

Denis Titov · Independent researcher · [PC-90409](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90409)

Proposed full written solution. In the stated lossless, single-frequency point model the two-section coefficient $\sqrt{5/(2\pi)}$ is optimal in the limit. The assertion allows every admissible spacing sequence. It does not rank finite layouts.

1. [Proof](proof.md) gives the general density formula, a length estimate using the two radiation endpoints and a necessary condition on both gaps next to weakly driven stations at optimality.
2. [Endpoint analysis](edge.md) transfers the length estimate to the objective and details the attaining sequence using the proposers' construction.
3. [Comparison and internal checks](review.md) identifies the main dependence on earlier results and the steps to scrutinize.

Run the following in this folder with Python 3.9 or later and the standard library.

    python3 -B check.py

Compare with [checks.txt](checks.txt). Tests of identities and constants use exact rationals and floating-point diagnostics. Last digits of numerical quadrature may vary. The asymptotic proof requires mathematical review.

[Development log](log.md) · [Selected technical record](trace.jsonl) · [SHA-256 file hashes](SHA256SUMS)
