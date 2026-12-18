# Development record for PC-2572

## Target and stopping condition

Determine a sufficient condition for conditional Gaussianization from arbitrary inputs, including unstable drifts. Check whether a necessary test survives squeezing. Stop after testing a precise converse and the scale of the comparison error, or on finding an uncontrolled input dependence.

1. The preservation of Gaussian inputs yields a tractable experiment on a thermal state and a reference. Conditioning must use the correct law for a changed preparation. Write the change with a bounded reference effect first. A direct division by the path likelihood would lose uniformity.
2. Interpolate only the cross covariance. The system anticommutator supplies the desired cross term and a residual reference quadratic. A double commutator cancels that residual. Estimate before likelihood division. A uniform-in-time maximal inequality removes the energy condition from the convergence assertion.
3. First refinement. To challenge necessity, let one quadrature variance diverge. Raw correlations can stay nonzero. A cosine tilt on a *fixed* reference coordinate and the standardized output quadrature produce a compact family of nonnormal densities on a subsequence. This yields a converse without convergence of the covariance.
4. Second refinement. The cutoff cost in Section 6 would give a weak exponent. Averaging after displacement recovers a thermal reference exactly. Weighted moment estimates with an occupation cutoff of order inverse squared normalized correlation give the stronger fixed-filter bound. To test it even for budgets below the thermal energy, use vacuum displacements and a half-line. The comparison is sharp only in its stated sense.
5. Verify finite Fock transforms, coupled covariance dynamics, energy dependence and both monitored oscillator choices. Try reversing the Gramian factors and dropping the correction. Check scalar algebra in Lean. A nonlinear, observation-adaptive change of the covariance coefficients would require a separate argument.

## Technical record

[Selected entries](trace.jsonl) include public problem identification, selected research searches with matching arXiv links, source identifiers and checksums, mathematical checkpoints, successive file contents and checks, and verification output. Times are UTC. Entries labeled as checkpoints are concise research notes. Technical search entries retain only the matched identifiers among the search results. The record is selective. Drafts are superseded by the final files. The output file and checksum manifest are derived during packaging.

The separate internal review is in [review.md](review.md). No independent verification is claimed.
