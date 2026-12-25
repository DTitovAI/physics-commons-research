# Work record

The problem asks for optimality of a fixed lattice profile against unrestricted competitors. The larger problem of computing the value of the hyperbolic discrepancy is separate.

1. Read the lattice question and formulate a one-sided variation for the interior cost. Require a linear gain comparable with the full logarithmic normalization.
2. Test with one-forms pulled back to the origin. A factor vanishing toward the pole cancels one of the Jacobian denominators. A nonzero mixed moment then selects a boundary sector. Count inverse centers to accumulate the gain and use the cubic kernel at forward centers for the cost.
3. Check the source for the regular lattice. The attribution on p. 17 of arXiv:2611.09697 anticipates the direction of the fixed-profile assertion. Add explicit credit to Oleg Ivrii and assess uniformity across varying groups separately.
4. Replace fixed separation in the cost calculation by a group multiplicity that also appears in the gain. Normalize the modulus by its maximum and test the two endpoints of the new scale parameter. This yields the bounded-diameter formulation in §7.
5. Run the finite tests with nontrivial phases, zero values, moment cancellation, stabilizer examples and translated disk cutoffs. Reproduce with the command in README.md.

The technical file contains selected UTC records of the source checks, mathematical notes, proof development and tests. It omits some commands, searches, edits and outputs. A dedicated GitHub search returned an HTTP error. A separate comparison used a local scan of the issue list updated from the repository. File hashes and finite tests do not substitute for external review.
