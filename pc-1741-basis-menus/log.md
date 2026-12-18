# PC-1741 · Development log

All dates and timestamps use UTC. The technical record lists selected operations.

## 2026-12-18

- Checked the card and works on shrinking factors, steering and incompatibility. The simulation must share the random basis choice across all output labels. A net for single rays alone does not give such a guarantee.
- Target a sharp order for the number of bases, a finite-size exact prescription for all d,m and an explicit certificate for an entire menu. Stop if upper and lower exponents coincide and the finite decision handles all real boundary cases.
- Consider the full flag manifold modulo relabeling. A support functional maximized at a target basis has vanishing first variation on the orbit. This suggests quadratic net error. A common relabeling test in the converse should force a covering of the whole flag manifold.
- First pass. Use the centered support of the whole tuple, following the simultaneous-cost perspective of PC-9857. Separate ordered flags from all relabeled flags. For the converse use conditional Haar errors and a simplex integral. For a constructive bound use the degree-two trigonometric dependence in a plane rotation, which makes the error quadratic even at a parameter boundary.
- First extension. Determine the exact onset and give a finite certificate including equality. Derived the polar test, the Vandermonde construction and a formula for minimal spanning budgets. The three-dimensional simplification uses supplementary Lemma 7 of Oszmaniec et al., also consulted on projective simulability. Checked the relation to Porto et al.'s individual-ray formula. A scalar-label test shows why deleting many-to-one maps is unsafe.
- Second extension. Seek a leading coefficient with a terminating error bracket. A uniform round covering misses flat supporting tests. Mix in a strictly curved aligned witness, take the local limit first and remove the admixture last. Stop with finite cube bounds that do not require all the original quadratic forms to be definite.
- Verification. Checked normalization, flat witnesses, chart boundaries and the compactness argument on near-contact frames. As a check on the finite optimization, supplied additive brackets by linear programming on a grid. Swapping ordered columns controls spectral spread even for arbitrarily large relative scalar offsets. See [review](review.md) for the precise checks and limits.
