# Thermal singularity for nested Ising spin loops

Denis Titov · Independent researcher · [PC-2570](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2570)

**Claim for review.** Proposed full written answer, for both signs of every fixed nonzero thermal parameter, on any bounded Jordan domain under the boundary approximation and minus-corner rule in the question. Independent review is requested. Neither convergence to a unique thermal limit nor any singularity assertion for a single spin interface is part of the claim.

1. [Main theorem and local overlap proof](proof.md). Assuming positive common mass, work in successively smaller interior squares. Agreement of original loop limits forces agreement of certain local products of reconstructed masses with positive probability.
2. [Observation on nested grids](grid.md). Conditional specific heats cancel the bulk logarithm in a second difference of the log probability of the explored loops. A summable cost of transferring successive critical estimators identifies the same measurable functions at the two temperatures.
3. [Separation by even products](pairs.md). A two-box mixing argument with four-arm errors controls covariances. The massive plane formula gives a nonzero signed logarithmic term. Summation over disjoint cells separates the two laws almost surely.
4. [Precise inputs and literature comparison](sources.md). Important dependencies include the two specific-heat theorems in Feng's preprint, critical magnetization reconstruction, FK ratio mixing and the full-plane spin two-point limit.

Run `python3 -B check.py` from this folder with Python 3.12, standard library only. The [output](checks.txt) checks finite identities including the turn pins and the crossed-cluster correction. It does not certify the proof or the limit. [Development notes](log.md) · [selected technical record](trace.jsonl) · [file hashes](SHA256SUMS).

Review priorities are the arbitrary-wiring step and deletion events in P2–P3, the square-lattice exploration with the extra pins in G1, the uniform transfer down to the last level in G2–G3, and matching only local records in Section 3 of the main proof.
