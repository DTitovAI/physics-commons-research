# Work log for PC-9857

All dated entries use UTC. Individual operations are timestamped in the accompanying technical selection.

## 2026-12-18

- Compared the public card and the original problem of qualitative equivalence with results on finite cutoffs and the one-sided Bell polytope. Goal is an exact test on fixed Alice operators for arbitrary finite Bob experiments. Check separately that every Alice setting is essential to the functional in the question.
- First route uses the known Helly cutoff, a finite list of Bell inequalities and optimization over positive subnormalized states sharing one sum. A dual semidefinite certificate is possible. Need to check existing work for overlap and for a more direct operator formulation.
- State-independent route. Gauge deterministic string costs by affine functions of their one-site marginals. For each cost, maximize over supporting planes of the lower hull. A common refinement of their optimality cones yields finitely many cost directions. Nonnegative dependencies among the directions remove the common hidden distribution. A single SDP per extreme dependency handles all shared states.
- Test if one can merge all Bob outcomes using the same supporting plane. For necessity of a large alphabet for arbitrary no-signalling data, try two opposite costs and equality on all saturating deterministic strategies. Need to handle simultaneous coarse-grainings of duplicated settings as well.
- The gauge hyperplane enumeration for the cube found 14 two-cell rays and 8 three-cell rays, with 167 minimal positive dependencies. A three-cell cost is max(x_i)-sum(x_i). Its opposite has two cells. The tight strategies give a lower bound for simultaneous outcome processing.
- An explicit quantum table is available using a trine, a perpendicular binary axis and tilted Alice axes. Obtained two different candidate local thresholds. Test both endpoints by rational hidden models, including joint use of all three singleton binnings.
- Checked the contact-rank argument for tied optimal bases, the one-label exception, and the common state in the dual calculation. Added a separate facet variant, the two-binary joint-effect reduction and a proof of sharpness for simultaneous processing of arbitrary no-signalling tables.
- Identified the example inequality as Pironio's Eq. (3). The new calculation for these data gives 5/6 and 10/11. Verified both endpoint models exactly and cross-checked the two thresholds with the normalized dependence list at five visibilities. At 8/9 removing three-cell directions incorrectly hides the violation.
- Independent internal scope and failure checks are in [review.md](review.md). Lean checked scalar implications and threshold arithmetic. The full proof, alphabet bound and novelty require mathematical review.
