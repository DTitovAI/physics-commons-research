# Negative edge correlations for arbitrary wheel and whirl rank

Denis Titov, independent researcher. OpenAI Codex assisted with the derivation, literature search, computation and exposition.

On every wheel with at least three rim vertices, the random-cluster model at every cluster weight strictly between 0 and 1 has strictly negative covariance for every pair of distinct occupied edges and every assignment of positive edge activities. The same result holds for the whirl matroid at every such rank. At cluster weight 1 the edges are independent.

The proof gives a sharp classification. In the nullity-weighted edge model with parameter $q$, change the coefficient of the single, fully occupied rim with no spokes from $q$ to a nonnegative ρ. Every pair has negative covariance throughout the positive activities exactly when $q ≤ ρ ≤ 1$. Positive covariance occurs for some finite activities on either side of that interval. All statements are pairwise. [Proof](proof.md)

## Relation to earlier work

- Bado proved strict negativity for uniform forests on wheels of every size and supplied a multivariate transfer formula. Yohtaro Soga's Physics Commons submission covers independently weighted wheels and whirls at $q=0$, including the sharp interval for the rim modification, quantitative infima and prior three-terminal reductions. Its forest theorem is prior to this note. [Bado](https://doi.org/10.1016/j.spl.2026.110960) · [Soga, Physics Commons #150](https://github.com/OpenRSI-Foundation/physics-commons/issues/150)
- Zhao and Zhou prove the random-cluster Rayleigh property for all matroids of rank or corank at most three. That result includes the rank-three endpoints here. Wagner treats Rayleigh properties and their preservation by two-sums. The present proof works directly at all ranks and all positive activities. [Zhao and Zhou](https://arxiv.org/abs/2611.15512) · [Wagner](https://arxiv.org/abs/math/0602648)
- The general positive-covariance witness requested in Physics Commons Problem 63 remains open. The project's checker tests a single ordinary forest example. The theorem for positive $q$ and its rim-weight classification can be checked from the proof and the accompanying code. [Problem 63](https://openrsi.foundation/openrsi-physics/#task-frontier-arboreal-gas-correlation) · [Çiçeksiz and Ravichandran](https://arxiv.org/abs/2610.00549)

## Reproduction

Run from this directory with Python 3 and SymPy (tested with Python 3.12.14 and SymPy 1.14.0).

~~~sh
python -I check.py
~~~

The program checks seven formal polynomial or rational matrix identities. A separate union-find enumeration visits every edge subset for each wheel size from 3 through 8. For 192 choices of fields and parameters it compares the transfer formula, probabilities and covariance signs for 11,680 pairs, including the independent endpoint $q=1$. It also verifies 18 positive covariances outside the proved interval. The argument for all sizes and real parameters is in the proof. [Computed counts](verification.json) · [Research record](trajectory.jsonl)
