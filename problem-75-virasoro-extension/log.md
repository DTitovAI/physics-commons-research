# Research log, 5 December 2026 (UTC)

The starting point was our earlier 0.04 certificate and the spin-window integrality approach used in the previous submission. The old 0.08 uniform bound covered [1.0029,1.0031]. We consulted the public numerical literature to compare scopes. This was a continuation with known baselines.

1. Refit signed lower and upper bounds using independent Laguerre coefficients at derivative order 77 for the point. Rounded to rational vectors and converted them to the project’s exact integer format. Tested the default CLI, its explicit-threshold replay and an independent sign proof. Several search candidates around 1/32 failed continuous sign verification.
2. Extended the charge cover using a fixed upper spin-one boundary in one interval and a charge-dependent boundary in an overlapping interval. The proof includes both endpoints.
3. To constrain a second scalar, removed one light copy in the crossing sum, allowed its dimension to vary, and searched for incompatible signed counts. Verified every possible first dimension for the second-primary bound. When the second scalar is at or above 0.2, a small interval of possible first dimensions remains.
4. Used scalar-only interval indicators to lower-bound the multiplicities in finite windows. Enclosed known light contributions in all their allowed dimensions. Verified the signed spin and chiral tails independently. Point certificates and certificates valid on a charge interval were evaluated separately. Only candidates that passed all continuous inequalities entered the manifest.
5. Compared the finite spectral windows with general successive-primary bounds, fixed-spin asymptotics and near-one estimates in the literature. Links and the scope of the comparison are in the proof. Optimization and rigorous sign verification use different numerical methods.

As controls the open verification rejects the point certificate at a gap of 0.025, an increase in the requested scalar count with the same functional, and a zero functional for a separated window. [Proof](proof.md) · [Verification and controls](verification.json)

The order-77 point search continued from the certificate at 1/30. The upper signed-count vector came from a search at gap 0.0328. A separately tuned lower vector moved the closing threshold to 0.0332. Both were rounded to the documented rational grid and checked on the continuous domain. The project verifier was also run at its original 0.10 target and at the explicit rational threshold 83/2500. [Final point verification](point-refinement-verdict.json)
