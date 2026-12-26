# Internal checks and limits

**Target.** The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15462) asks for support contradictions on the photonic example, a characterization for unequal ranks including the equal-slice example, and the role of non-Hermitian observables.

| Question | Evidence and limits |
|---|---|
| Support contradictions | §§2–4 give a necessary and sufficient state test, an explicit menu for the first example and an existence proof with a terminating algebraic search for the second. |
| Pure two-party threshold | §3 uses amplitudes. With normalized squared Schmidt weights the condition uses their square roots. Exact equality gives avoidance. |
| Strict products | §5 gives the stabilizer criterion and negatives on both examples. A general infinite stabilizer may give an infinite span problem. |
| Role of labels | §6 separates the two notions at maximal logical contradiction. No numerical definition of strongest noise tolerance is assumed. |

**Attempt to break Theorem 1.** A compactness argument on continuous measurements would fail if rays could escape a strict inequality in a limit. Here it is the output of each *fixed* measurement that is a finite discrete coordinate. Simultaneous choices need no regularity. The union of picked rays gives a Cartesian product of allowed answers only because arbitrary combinations of local settings are tested. The complement may accumulate at a hyperplane, which is why a single strict separator was avoided. A maximally mixed state has no forbidden product ray and necessarily fails the test for a contradiction.

**Independent trace argument.** Instead of a Fourier basis for $A$ in §3, use a unit vector with all coordinate moduli $1/\sqrt d$ in its eigenbasis, with independent random signs. It is exactly $A$-null, and the expectation of its projector is $I/d$. Nonnegativity of the dual form on each such ray again gives a nonnegative trace. If the positive eigenline of $B$ fails to maximize the reduced-state quadratic form at equality, the last inequality in §3 becomes strict in the wrong direction. The zero slice of the score cannot be admitted indiscriminately. For amplitudes proportional to $(2,1,1)$, vectors $(1,1,1),(1,-1,-1)$ both score zero and have zero joint amplitude. The opposite-tail rule excludes one. For two equal Schmidt coefficients the same tie argument is needed. No statement about a positive local fraction uniform over arbitrarily many inputs follows at equality.

**Cross-check on the examples.** In §4.2 the squared two-level block has trace 3 and determinant 1 independently of the equatorial phase. It has no common top eigenvector across the two Charlie settings. Allowing a separate Bob flag for each setting would invalidate the proof. The required flag is shared by compactness for simultaneous avoidance. Both (3,3,2) examples have the same two determinant multiplicities, even though the ranks of the coordinate slices differ between examples. For the first, the explicit support test uses both signs and independent lists, and the Peres construction gives a separate projective check.

**Strict test controls.** Products of Hermitian matrices need not be two-valued at a site. The generic real parameter in §6 avoids both accidental product collisions and encoded ratios of order three. Zero products require separate treatment before encoding. In the shift test, replacing all right sides by 1 would allow the constant assignment. The program checks all actual assignments. The example has an explicit bipartite auxiliary resource and makes no irreducibility claim.

All checks are internal. The finite counts in [checks.txt](checks.txt) do not establish the separation or compactness arguments.
