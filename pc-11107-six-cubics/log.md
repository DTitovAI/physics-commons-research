# Development and verification

The selected technical entries in [trace.jsonl](trace.jsonl) carry UTC timestamps. This log explains which parts of the exploration led to the paper.

1. I compared the elimination in #2817 with the independent-edge correction in #3244. I first considered a smaller system of critical equations on the support faces and product starts for their solution. That route still requires very large objects. No new matrix-size theorem from that exploration is claimed.
2. A local switch to a generic rational endpoint gives a polynomial path in centered coordinates. The first nonzero coefficient in each sign polynomial controls an initial interval. Taking all coefficient-square times removes the need to compute a second elimination for each discarded word. This became Section 7.
3. To get actual short boundary equations I fixed a zero pair marginal. The shared source has two disjoint roles. The active responses can be represented by independent bits whose four joint masses with each of the two third-party outcomes are constrained by an overlap interval.
4. A first test retained the gate bounds, linear inequalities and discriminants. Small grids suggested that the gate checks themselves were redundant. Two endpoint factorizations explain why. The sum relations imply intersection and a linear cancellation gives rational witnesses.
5. Explicit points with precisely one active test yielded the degree obstruction. An exact script retained all interval bounds for comparison. Another check used SymPy over the rationals on the six factors and their active patches. The auxiliary Lean file was checked with Mathlib. Rerunning after narrowing the scope of unused typeclass hypotheses removed the initial linter warnings.
6. For positive joint mass, suppressing the less likely success at each shared source gives one-sided estimates. In the other direction, a two-level allocation of independent signs corrects an asymmetric model. The example uses a boundary witness from the cubic test itself. Its moments and all eight probabilities were verified in exact arithmetic.

The file versions in the technical selection are intermediate snapshots. The standalone files contain the final statements. No official checker is listed for this problem.
