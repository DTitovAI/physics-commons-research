# Internal checks and scope of PC-1389

This is an internal attempt to find counterexamples. It records the checks separately from the proof. No external assessment is asserted.

## The physical quantity

- The prescribed Bell overlap involves the channel on an off-diagonal input. Substituting the population transfer amplitude for the coherence amplitude changes the fidelity by more than 0.03 in at least one test. For the correct expression, [crosscheck.py](crosscheck.py) compares three matrix-unit evolutions under the full four-level generator, including the bare rotation and an accumulated heat variable, with the reduced formulas. All seven cases agree to within $2\cdot10^{-11}$ for fidelity, heat and dimensionless cost. These are floating-point diagnostics.
- With zero exchange the delivery channel is independent of the sender and the fidelity is $1/4$. The resulting receiver entropy still contributes to the joint cost. Resetting the receiver would change the question.
- Upward and downward transitions alone specify the usual two-jump model in the earlier submission. If other bath terms are free, detailed balance of those transitions cannot suffice. Section 7 gives two models with the same rates and different feasibility at $7/20$.

## Attempts to escape the six families

1. A minimum at a critical point of the fidelity constraint could defeat an ordinary multiplier argument. Varying the diagonals keeps both channel coefficients fixed. When both diagonals vanish the two separate variations at positive temperature move the offset in opposite directions. Section 3 treats the zero and reversed thermal bias cases separately. The separation in Section 4 concerns the entire reachable set at fixed time.
2. Three rapid simple switches could survive the first-order test. Multiplying shifted matrix exponentials through second order over rational data gives 52 checks of the normal second derivative. The sign is positive in the null direction for all positive spacings by equation (11). A reduction in drive on a separate interior interval has the opposite sign. The implicit-function step makes this a genuine full-rank return with positive slack.
3. A switching function that vanishes on a complicated closed set needs separate treatment. The conserved quantities force the same type of zero everywhere. In the double-zero case the drive vanishes almost everywhere on the zero set and every completed excursion has the same strictly positive duration and central propagator. Such excursions can be merged. The theorem promises a short representative in general.
4. Tangencies and identically satisfied fiber equations can be invisible to a sampled sweep. Section 6 keeps chart endpoints, vanishing coefficients, exceptional fibers and constant branches. The finite prescription uses exact scalar roots and sign tests. It gives no uniform effective root isolation guarantee for arbitrary real input.

## What the finite example proves

An early grid suggested a small improvement over a pause followed by a positive pulse. This alone gave neither a feasible witness at exact fidelity nor an exclusion of competing protocols. [check.py](check.py) encloses a sign change at an exact level, tests the six triangles and all their edges, then encloses every possible minimizing pair of durations. It tests 17,478 boxes and retains 141. The lower bound on all pattern edges exceeds 0.308173 in units of $k_B$. The upper bound from the witness is below 0.308135218.

A nonzero pointwise Jacobian would not by itself establish global injectivity. On the entire enlarged rectangle for the remaining pattern, the interval determinant for independently bounded entries lies in $[-0.953580,-0.953540]$. This includes the determinant of every segment-averaged derivative. Existence comes from compactness and elimination of all alternatives. In this example the absence of complete excursions makes the durations and the protocol unique up to null sets. General uniqueness is left unspecified.
