# Technical work log

Work date 2026-12-25 UTC. The accompanying selected record supplies times for the recorded events.

- Compared the Commons question with the planar phase transition and the discussion of higher dimensions in Bowen, Michelen and Perkins. The packing approach requires extra information on finite-radius densities. A proof of horoball rigidity alone would leave that step open.
- Examined distance-ordered deletion and uniqueness estimates. Direct sup norm contraction gives a lower bound on the threshold and stops at normalized activity $e$. Reversed the problem by prescribing the intensity instead.
- Used alternating cuts in the inverse derivative. A bound on each forward path alone depends on volume. Regrouped differences by the rightmost uncovered cut, then used disjoint returns of a hyperbolic walk. Checked zero-density extension and exhaustion.
- Examined periodic log-height profiles. A fixed frequency fails to control the complex phase for arbitrary radii. Tuned frequency over an interval of order $1/R$ and used the mean as a second variable. Kept the higher-harmonic gap fixed through the contraction.
- Ran the exact cut and covariance comparisons and numerical mode checks. Reviewed the specification and the distinction between nonuniqueness and isometry-invariant coexistence. Added the reference on general virial inversion.

The technical record is selective. It contains calculation and drafting excerpts, including intermediate file versions. It is not a complete export.

The internal command was `python3 -I -B pc-14287/check.py` from the paired work directory. Three inverse formulas agreed on 240 inputs and all 36 covariance entries passed. The linear diagnostic used 81 phases for each of three exclusion distances. These are finite checks only.
