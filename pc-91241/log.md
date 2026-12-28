# Development notes and internal review

28 December 2026 UTC. Times refer to recorded technical events.

- 18:40–18:45. Located the problem, the proposal and #12034. Read the unrestricted analytic bound, the separated-plate argument and the limitations of a direct comparison at two frequencies. A nearly orthogonal junction can undo an arbitrarily long propagation. Replacing every normalized product by the product of its norms would miss precisely this effect.
- 18:51. Replaced a list of changes of axis by the actual motion of a propagated complex line. The squared variation on a single constant piece costs log norm even when that piece is much shorter than the inverse probing frequency. Using the number of pieces once yields a small variation per unit thickness.
- 18:56. Differentiating overlap with a second line at imaginary frequency forces almost pure expansion or contraction. An integrated barrier pins the contraction fraction. In a separate estimate, summing the motion squared within physical blocks replaces an a priori bound on each bridge.
- 18:58. Wrote the two statements with different quantifiers and checked the role of each assumption. Ran python3 -IB check.py and python3 -IB crosscheck.py. Exact samples comprised 5,625 projector checks, 5,915 chord checks and 6,970 induction checks. The independent propagation diagnostic used 120 runs and tested blocks with 2,048 thin plates.
- 18:59. Repeated the public submission comparison. The relevant text baseline remained #12034 and the proposal. Rechecked the signs in the normalized propagator and the endpoint convention.

## Falsification checks

1. Two equal, oppositely expanding blocks compose to the identity at imaginary frequency. This defeats an inference from individual gains alone. The second program checks the cancellation and tests small noncommuting perturbations of a cluster.
2. When $L$ decreases, total variation $o(T)$ alone gives no $o(TL)$ estimate. The proof uses the number of pieces within each block only in this case.
3. Small mean slack controls frequency averages. Its sign supplies a uniform lower inequality, but no uniform two-sided convergence of the contraction fraction is claimed.
4. Unused thickness and a possible final incomplete block are accounted for before dividing by $TL$. The large-budget limit at each density permits $T/R$ to grow.

These are internal checks. The necessary occupation profile has not been shown impossible.
