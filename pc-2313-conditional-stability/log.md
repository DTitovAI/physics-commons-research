# Technical work log

All times below are UTC on 2026-12-18. [Selected technical record](trace.jsonl) includes source metadata, intermediate estimates, attempts, file versions and numerical outputs. Local paths have been masked where present. The final proof supersedes intermediate comparisons in this record.

- 14:19–14:21. Checked the [card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2313), the binary obstruction and the related issue 68. Changed the target to a sharp modulus at fixed observed dimension. The qualitative negative answer is known.
- 14:24–14:28. Tested a comparison of posterior states, then a strip calculation for noncommuting registers. The right side of the strip permits a common reference amplitude with the desired marginal weight. The left side alone gave the wrong weight.
- 14:30–14:33. The attempted unrestricted trace simplification failed the factor-order check. Retained it under a commutation hypothesis and introduced depolarization on the observed register to obtain an unrestricted bound. Used two independent offsets of a cyclic index to get conditional independence at the hidden variable and a first-order entropy difference for a one-bit output. Checked the literature on rotated recovery.
- 14:35–14:37. Rechecked the locations of the two information errors. Constructed the whole discrete law and evaluated matrix powers for a generic four-qubit state and two modifications with compatible marginals. Ran `python3 -I check.py` and `lake env lean Bounds.lean`. The unsupported trace identity fails on the generic test. The estimates used in the final proof passed.
- 14:44–14:45. Compared the written Result 1 accompanying issue 68, checked for overlapping stability results and reran the numerical program from the artifact directory. For cycle sizes 6 through 2048 the last ratio of the gap to the square root of the error sum was about 0.102325. The analytic lower bound applies at every sufficiently small budget. See [checks](checks.txt) and [Lean report](lean-report.txt).

This is a selection of technical actions. The full stability and sharpness claims need independent mathematical verification.
