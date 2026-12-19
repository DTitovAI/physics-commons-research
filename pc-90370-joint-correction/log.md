# PC-90370 · Development notes

Work on 2026-12-19 UTC. The [technical selection](trace.jsonl) records operations and summaries as logged. The timestamps of summaries can be later than the exploratory runs.

1. Compare the scalar overlap relaxation in the proposal with the independent-site equations. Explore replacing the free product by a population-dependent vector. Singular-vector constraints on sampled derivative matrices for simple cubic sections gave only about 2.41 before continuous verification. Adding a scalar overlap term still left little or no margin over 2.480079. No such search output is used as a bound.
2. Differentiate a product involving the **joint ground amplitude** and both excited arms. The term coming from the ground amplitude changes the cost of overlap motion when both arms are occupied. Use the separate laser caps before taking an upper bound on the speed.
3. An exploratory scalar minimization with coefficient 0.15 suggested an integral near 2.526. Test the full angle constraint and variations of the coefficient. Keep the simple constant since it is sufficient to get a strict advance.
4. Introduce the ratio and inverse product variables in [the proof](proof.md). Bound the mixed square root by an affine function. Use exact rational tangents in the last variable. Clip the tangent parameter at 6.5 to retain the imbalance term while keeping the certificate above 2.52512.
5. Test the algebra separately and bound what this family of potentials could ever certify by using two sets of normalized states. These tests explain the remaining gap.

The record is a selection of technical events, including some file revisions, search outcomes and test runs. Some numerical searches, failed runs and exploratory programs are omitted. Only the delivered proof and exact certificate support the numerical theorem.
