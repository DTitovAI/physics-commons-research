# Internal review of PC-7513

**Partial result.** Effective two-sided approximation of the sharp constant for $d\ge 2$, $1<p<q\le\infty$ and $s=1-d/p+d/q>0$, with a truncation bound uniform over bounded open convex domains of arbitrary eccentricity. The series (2) telescopes the upper approximations to the reciprocal embedding norm. Computing its coefficients still requires exhaustive maximization. The checks concern small sublists, error estimates and the cost calculation only. The sharp value in usable form remains open. The cost comparison in §1 uses the explicit upper bound on the width, independently of the actual widths.

**Very long and thin domains.** No fixed box contains every normalized domain. Section 2 bounds one width using at most $d+1$ support normals, then integrates over translations to keep a good local ratio. The Jensen sign is essential. The center of the unit ball need not lie in the retained patch. The enlarged-hull argument uses support values of the original body and never assumes a unit ball remains in the patch.

**Loss of mass.** The rounded array could vanish. The inequality $B\le T_n E$ is still true in that case. The errors are additive before division, so a small unknown denominator creates no gap. Rounding is downward for nonnegative data and the value step gives norm error at most $h^2$. No sampling of the original unsmoothed test at points is used.

**Boundary and endpoint checks.** The sum over permutations includes exterior cubes touching occupied nodes. Shifts are removed before taking the norm of the common vector gradient. A componentwise bound without this step would lose a fixed dimension factor in the leading term. Recovery uses an arbitrarily small extra ball to give compact support inside the domain. At infinite $q$ the localization bound uses a maximum and (4) is integrable since $p>d$. At $s=0$ it would fail. That endpoint is excluded.

**Numerical scope.** Exact simplex moments on small sublists and the width factor were checked. These are local tests of formulas. The proof of the infinite-domain result is analytical. No full-list numerical optimum or independent expert grading is reported.
