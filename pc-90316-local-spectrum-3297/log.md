# Development record for PC-90316

- Compared the dense-square question, the unrestricted cost construction, the rank threshold and the later finite-rank supplement. The sufficient overhead in the supplement can grow with n.
- Examined whether a compression of the pulse or an overlap count from a projection dilation would suffice. A count bounded by the excess rank can disappear under weak limits. Kept the defect of a single effect and the four nearest cells.
- Tested stationarity by moving a common rank-one term between adjacent decisions. A mean-zero vector survives this first test. Joint rotation of the two modified measurements forces a distributional eigenvector and removes that possibility.
- Decomposed escaping vectors using two successive spectral cuts. The local column limits obey rank-one domination. This converted weak convergence into strong convergence at the unrestricted coefficient.
- Compared a loop on each side of the position origin with a Hardy multiplier and the identity. Checked the tail interaction and the sign of the index. Replacing a projection defect assumption by an arbitrary spectral gap gives the full essential spectrum.
- Verified the scalar algebra, tested weak-limit and coefficient mistakes and included an alternative Hardy basis calculation in the internal review.

The selected technical record contains source retrievals, scientific checkpoints, implementation and verification. Early alternatives are summarized. The final proof controls the statements submitted.

## Revision of 19 December 2026

The earlier comparison missed [Zhang and Cui's stronger prior answer in #2902](https://github.com/OpenRSI-Foundation/physics-commons/issues/2902#issuecomment-7838728721). The fixed-overhead bound in (1) is now a weaker corollary of the local argument. The proof, priority note, checking guide and summary supersede the original presentation. The original selected trace remains historical.

The requested new derivation of §§3–6 is documented [separately](fresh/README.md), with a new scientific input and a record starting at the first operation. The mathematical targets and one possible index method were supplied. This is a new derivation with stated inputs, without a claim of rediscovery or priority. [Selected revision record](revision.jsonl) covers the editorial changes and control tests in the coordinating work.
