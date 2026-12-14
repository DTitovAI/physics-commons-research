# Perturbations that break the ABC symmetries

**Corollary.** There is a $C^1$ neighborhood of the vector field on the torus in which the following hold for every *autonomous* field, with a possibly smaller positive separation constant.

* Bounded-error tracking of every path of maximum-norm speed at most $0.06317$ in turns. All vectors in that closed cube are individual limiting velocities.
* Every winding $k$ over some period of duration at most $15.829 |k|_\infty+5500$. The [exponential count](abundance.md) holds with $15.829$ replacing $T$ in the budget.
* Entropy above $0.0134$ on a bounded invariant lift.

In particular the conclusions hold near equal ABC amplitudes. No numerical radius for the neighborhood is claimed.

## Recovering the charts

Keep all lifted charts and their prescribed affine copies fixed. Modulo integer translations there are only finitely many such copies even when inverse words are included. The linear parts are signed permutations and translations are in the quarter lattice. At the reference field all inequalities for these copies follow by symmetry. Transversality on each compact source square gives a $C^1$-continuous family of nearby target-plane maps and durations by continuous dependence of finite-time flows and the implicit function theorem. Here each map follows its original crossing, with the same strict plane bracket, with no assertion of first return. All lower bounds on flight times, the strict inequalities (1), the passage time windows and the disjoint departure windows in [the main proof](proof.md) persist after one sufficiently small perturbation. For the last assertion the backward interval formulas have strict margins, or one may use compactness of the finite chains. The source-plane transversality on a small box also persists. Take the field sufficiently close that speed is at most three radians per unit time, so the short-time separation argument still works.

The letters now specify charts geometrically, and their landing maps depend on the current affine copy. This is a finite-state dependence. The contraction and common-prefix estimates only compare sequences on the *same* copies, so they require no remaining symmetry of the field. For a word translating by an integer vector, the landing maps repeat by torus periodicity. In particular the winding words and bounded excursions persist. The time bound for a loop is now $15.829$ uniformly, and the sum of switch costs in one circuit is $1648$. The periodic and entropy proofs use only these upper bounds, separation and the algebra of the fixed charts.

## Tracking with several loop times

Use $r=0.06317$, so $15.829r<1$. In a circuit containing $N$ loops the total time is within $0.001N+1648$ of $15.828N$, irrespective of the orientation. Use the forecast time $15.828 N$ in the rounding construction and take the allowed center error
$$
 E=1+r(0.001N+1650.02).
$$
Choose $N$ fixed so large that $E+13+15.828rN<N$. The required translation lies inside the sign cube after removing the fixed offset, and the next error is at most $E$, by the common-prefix time estimate. The within-block speed bound is uniform and the same compactness argument gives two-sided tracking. Straight paths give the stated closed cube. The proof uses strict slack in the velocity radius. It does not assert persistence of the outer boundary of the rotation set.
