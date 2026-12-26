# Internal checks

| Requirement | Test | Outcome |
|---|---|---|
| Same stabilizer under arbitrary generators | Try separating a square, allowing mixed or redundant generators | A restricted square would commute with all of them and violate a star. The argument uses the entire group. |
| Connected graph on qubits | Try incident edges in the same direction at a leaf | A second factor always gives the intermediate edge. The cylinder is needed for dimension one. |
| Uniform Assouad exponent | Let a ball hit a long tooth far from the spine. Also take an arbitrarily small covering radius. | The clipped long tooth costs only the length inside the ball. Counting singletons handles subunit radii. |
| Distortion with arbitrary scale | Limit the ambient estimate to radii strictly below the diameter | Short geodesic displacements keep the packed balls inside an allowed radius. The ratio cancels the scale. |
| Nontrivial logical information | Test small complexes and ranks under binary row operations | All five examples have the predicted CSS rank and logical pairings. Exact syndrome enumeration below distance is limited to examples with at most 300 qubits. |

An alternative check of the fragile generator argument uses commutation signatures. For each edge of a square take its column of local anticommutation bits against the proposed list. Their binary sum vanishes. A zero sum on a proper nonempty subset would also be zero when the rows are combined to recover any vertex star. At a boundary vertex the recovered entry is one. Thus the square is a minimal column dependency and cannot split into two parts with no shared generator.

A separate check of the obstruction uses the two scales $1/2$ and the diameter bound. If one inserted an exact power estimate at the critical exponent, the ratio of the required to the allowed number of balls would grow at least like $(\log N)^k$. This is consistent with finiteness of the Assouad dimension as an infimum.

The known positive examples in Lu and Ding impose no uniform endpoint constant on other codes. The claim concerns the quantifiers on the card, leaving stricter classes with an additional growth hypothesis open. All checks here are internal.
