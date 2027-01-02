# Technical work log · 2027-01-02 UTC

[PC-91640 · Local additivity of Rényi output entropy](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91640) · [Xiaotian Li, problem proposal #15993](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993) · [#16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156) · [#16187](https://github.com/OpenRSI-Foundation/physics-commons/issues/16187) · [#16577](https://github.com/OpenRSI-Foundation/physics-commons/issues/16577) · [#17800](https://github.com/OpenRSI-Foundation/physics-commons/issues/17800) · [Yang and Gour](https://arxiv.org/abs/2612.06433)

I revisited the obstruction to one-sided compression in #17800. The earlier test loses part of the input norm when a support moves. I used rank truncation with the Schur complement as the error and studied the spread of the remaining squared singular values.

First I looked at off-diagonal tangent blocks. Controlling the two same-side tensors through individual copy norms led to estimates involving many scales. Contracting the joint remainder by one matrix entry produces an actual direction in each factor. Its opposite block is small and its new residual is controlled even after phase changes. Polarizing the graph Gram product and testing both orders makes each correction scalar modulo the required error. Applying the same identity to adjoints completes the induction.

The irrational-order case follows from semialgebraic projection and distinct powers of monomials on a graph. The split case uses two fixed positive scalings. The last example tests a boundary where the scalar-chart argument cannot be used.

The [technical selection](trace.jsonl) contains UTC-stamped research notes and source comparisons made during the work, snapshots, recorded verification inputs, outputs and exit codes. This is a partial technical record. It omits personal data, some tool calls and intermediate calculations. Timestamps mark when records were made. Early notes and drafts can contain errors or superseded trials. Use the final files for verification. The catalog specifies expert review and lists no checking program for this problem.
