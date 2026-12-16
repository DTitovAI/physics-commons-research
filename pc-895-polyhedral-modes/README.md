# Protected eigenvalue counts from a bulk symbol and a polyhedral cut

Denis Titov · Independent researcher

**Partial answer to [PC-895](https://openrsi.foundation/openrsi-physics/#commons/p/PC-895).** Use arbitrary finite-range, translation-invariant matrix hoppings. Cut $k$ directions by the integer dilates of a convex lattice polytope and keep the other directions periodic. Work per parallel momentum. Protection here is uniform separation of a chosen complex contour against perturbations small in operator norm, with a bounded algebraic count inside. This specifies both the observable and the stability requirement.

1. [Theorem 1 and finite algorithm](cones.md). This protection holds **if and only if** every nonvertex tangent model avoids the closed disk and every vertex model avoids the circle. A terminating local walk test on algebraic inputs satisfying the gaps computes an integer per vertex. Their sum is the exact open-sample eigenvalue count for all sufficiently large sizes. The spectral subspaces localize exponentially, including for defective eigenvalues. The integers are invariant within these gaps.
2. [Theorem 2](singular.md). Under only the nonvertex point gaps, a second finite procedure computes signed corner indices. The associated small singular values need not give finite eigenvalues near the target. The positive parts of the indices give a lower bound. Actual kernel dimensions give the exact number of collapsing singular values.
3. [Examples](examples.md). Two collapsing singular values coexist with **no** eigenvalues in a fixed disk, robustly under small perturbations of any fixed range. Other open sets give four isolated square modes or three triangular modes. These examples use no exact symmetry constraint on the allowed perturbations.

The count is for codimension $k$ when opening $k$ directions with the specified geometry. Changing $k$ changes the experiment. For a fully open polytope the theorem counts isolated vertex groups and tests whether a bounded protected island exists. It does not separate a family of edge bands embedded in the spectrum of larger faces, give a simultaneous decomposition of all hybrid skin modes, or classify arbitrary terminations. The equivalence for protection uses arbitrary norm perturbations. The separate exclusion example proves stability even within a fixed-range class where such a converse would fail.

## Relation to prior results

* The background is the failure of conventional Bloch predictions in [Bergholtz, Budich and Kunst](https://arxiv.org/abs/1912.10048). Compare general non-Bloch spectra in [Xiong, Xing and Hu](https://arxiv.org/abs/2407.01296) and exact model families in [Yang and Bergholtz](https://arxiv.org/abs/2405.03750). The integers here are computed by truncated bulk hopping words with the cut imposed at each step. They are relative to a spectral window. They need not be fixed by the bulk point gap alone.
* [Hayashi](https://doi.org/10.1007/s00220-022-04600-w) gives a quarter-plane index via extended symbols. [Sirker](https://arxiv.org/abs/2602.13916) treats half- and quarter-plane Toeplitz operators and splitting of singular values. This work does not claim priority for a singular-value correspondence or the utility of a Fredholm index at a corner.
* [Lindner](https://www.tu-chemnitz.de/mathematik/preprint/2008/PREPRINT_15.pdf) establishes a general finite-section stability criterion using limit operators. Compare also [Chandler-Wilde, Chonchaiya and Lindner](https://arxiv.org/abs/2401.03984) for local spectral inclusion methods. The inverse-stability part is established theory. The proposed contribution here is the bounded-rank characterization with per-vertex algebraic counts, exponential trace-norm comparison, a certified finite walk computation and the robust fixed-range exclusion example. These use classical resolvent and localization techniques. Independent checks of the scope and novelty of this combination are requested.

## Verification

See [development and audit](log.md), [technical entries](trace.jsonl) and [hashes](SHA256SUMS). With Python and NumPy run

```sh
python3 -B check.py
python3 -B stress.py
```

[Sample output](checks.txt) is for the first program. [Walks.lean](Walks.lean) checks noncommutative polynomial identities and two scalar estimates. Run `lake env lean Walks.lean` in Lean and Mathlib 4.35.0, see the [report](lean-report.txt). The general results are written proofs.
