# Work log · Problem 60

See actions.jsonl for the dated technical record, including the initial comparisons, file versions and check outputs. Times are UTC.

The regular-level flux requires a topology term. The check at a critical level will use optical second variation, local analyticity and regularization of the gradient norm. The target is a quantitative equality with both horizon variance and bulk terms.

The source freeze is 2026-11-06. The search screen included a listing for 2611.31474. No proof or result from that listing is used. This is independent research outside the scored runs.
## Flux calculation and checks

1. The regular calculation gave a shear square and a tangential logarithmic gradient term. Computing the horizon limit required the half factor in the normal derivative of the second fundamental form. A calculation using only regular intervals would not suffice.
2. The optical index trace excludes distinct covering lifts of the large sphere. Static analyticity and separation then exclude critical surface patches. The positive regularized divergence has ball growth at most quadratic, which removes any residual critical measure.
3. The signed Euler term makes unrestricted monotonicity unjustified. Above lapse 1/sqrt(2) a single integrated Euler condition gives the required comparison. On lower levels the flux is at least 2 pi, which controls the sign directly by the Gauss equation even for nonpositive Euler characteristic.
4. The command python3 -IB check.py tested 90 exact Schwarzschild–AdS model points and 90 further examples using two different local lapse choices. Suppressing the mixed term failed in all 90 nonconstant-gradient tests. The explicit example has value 7/1296 for the mixed term.
5. The command lake env lean Flux.lean checked the coefficient and sign calculations independently. The exact local version and output are in lean-report.json. The geometric and analytic arguments remain written proofs for review.

No full Lean classification has been submitted to the official checker. A sign condition and a rigidity mechanism beyond the supplied equality case are still needed.
