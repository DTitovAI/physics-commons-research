# Work log · Problem 57

See actions.jsonl for the dated technical record, including the initial comparisons, file versions and check outputs. Times are UTC.

The strategy is to pay for two independent predecessor distances from the same Voronoi defect. The first bound concerns pressure. The next two targets concern angular order and the sum of squared positional errors. The lattice is to be recovered in the interior.

The source freeze is 2026-11-06. The search screen included a December listing, 2612.01830v1, mentioning variations of contact distances. No proof or result from that listing is used. This is independent research outside the scored runs.
## Pressure calculation and checks

1. Section 2 of the companion note turns a tangent-line deficit into control of *all* six contacts. The first attempt, directed integration against two predecessor distances, leaves a bounded pressure error. This is sufficient for order bounds, insufficient for the density coefficient.
2. Control of the gradient jumps of a developed triangulation yields a near-rigid frame on each sufficiently cheap square. The orientation estimate needs only total jumps across edges. For the positional estimate a three-direction inequality avoids a diameter loss.
3. The sharp step conditions on tile boundaries and takes one common uniform law on the enlarged polytope. Averaging maximal section volumes separately would lose the shared slack budget. The averaged upper bound is instead applied to log volumes at random section origins. The factor 1/2 comes from the edge multiplicity, the area derivative and the six rotations.
4. The main count avoids multiplying a fixed boundary fraction by log activity in the limit. A separate projected-increment entropy estimate on pinned rhombi gives a bracket on the constant and a power remainder.
5. The command python3 -IB check.py checked four triangular configurations and a square tie case, plus three finite fits. The command python3 -IB tiles.py checked 11,746 tile occurrences in eight finite tests. The maximum multiplicity for each tested grid was two. The size-two pinned volume is twice the square root of three. The widths for large k are evaluations of formulas only.
6. The command lake env lean Bounds.lean checked auxiliary algebra, including the projection-loss and logarithmic estimates. A redundant tactic was removed. The exact local version, output and file hash are in lean-report.json. The full entropy and geometric arguments require review.

No official transition proof was submitted to a checker. The question of coexistence at fixed finite activity is left open.
