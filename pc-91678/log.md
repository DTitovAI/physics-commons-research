# Technical work log · 2027-01-01 UTC

[PC-91678 · Peak shear in a nonacute triangular shaft](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91678) · [Xiaotian Li, problem proposal #17944](https://github.com/OpenRSI-Foundation/physics-commons/issues/17944) · [Li, Xie, Yang and Yao, Conjecture 3 and Theorems 1.3–1.4](https://arxiv.org/abs/2406.04790)

1. Compared the proposed statement with Conjecture 3. Adopted the known localization on the longest side. Integrated the analytic stress slope twice and checked corner continuity separately for the logarithmic endpoint.
2. Introduced a trial separating parameter to avoid inverting an incomplete beta function with very small shape parameters. Divided out the symmetry zeros before taking interval bounds. Used reflection and duplication to remove the right-angle singular factor.
3. Checked sign enclosures over the entire rectangle. Recomputed the integer subdivision with a second implementation using JavaScript BigInt. The leaf count and extremal signed integer enclosures agreed. Both implementations use the same mathematics.
4. Compared to direct beta functions and inverse quantiles at 2,016 dyadic points. Checked that two changes to the separating coefficient invalidate the respective comparisons. The quantitative strengthening uses the first certified margin only after establishing both signs.

The [trajectory](trace.jsonl) contains selected technical events, including intermediate and final proof text, source comparisons, executable inputs, times of recording and local output. It is a partial record. It does not contain every search, calculation or tool call. No official checking program is listed for this question.
