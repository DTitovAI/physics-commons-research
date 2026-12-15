# Work log · Problem 40

Dates in UTC. The public OpenPhysics-Bench card supplies the question and the technical record describes selected work and checks.

## 2026-12-15 · investigation

* Compared both official powers and the public results. Read about the separable estimate in Souza, Tobasco and Doering and branching in Alben. My PC-729 work motivated looking at the current at each height. A global logarithmic estimate from a different problem did not give useful numerical restrictions here.
* First split velocity curvature from bulk dissipation and temperature vertical derivatives from horizontal ones. Testing at both walls and in the bulk gave an exponent of 6/11 in a bounded band. Exploratory runs of python3 shape.py and python3 opt.py used matrix norms for a discretized layer test. Even a trial coefficient near 0.222 did not exclude a single harmonic at either quoted heat current. The proof does not use this coefficient.
* Testing every wall depth gives an interval-covering constraint for the spectrum. If there are m frequencies, the endpoint exponents obey a recurrence with contraction 1/4. Trial fields in the averaged-flux relaxation suggested matching the two costs at each depth y by a local vertical amplitude of size sqrt(k*y) until k*y reaches one. The residual in the full equation has additional oscillating modes.
## 2026-12-15 · extension and finite checks

Diagonalized the fourth-order horizontal quadratic form on the velocity span. The low part uses the vertical derivative of the temperature fluctuation and the high part uses its horizontal derivative. This avoids an assumption on the temperature profile. A geometric allocation of the level budgets gives a relaxation construction uniform in rank. The RMS approximation result retains an explicit remainder.

For the band estimate a symbolic integral attempt stalled. Polynomial moments in python3 layer.py gave the exact kernel cost and estimated the four endpoints. Rechecking the powers in the joint minimization corrected a draft bandwidth exponent to 4/11. The resulting ratio condition grows like the one-third power of the power parameter up to the indicated logarithms. The exact runs python3 verify.py and python3 example.py passed. Four rational tangent bounds and twelve finite examples check the algebra. Each polynomial example deliberately retains a nonzero oscillatory residual and is excluded as a physical witness.

The technical record uses operation times for saved edits, modification times for exploratory snapshots and recording times for notes, all in UTC. Private details are removed. This is a selection, not a complete raw session export. No external flow-file replay or official numerical score is claimed.
## 2026-12-15 · physical temperature range

A final check of the reciprocal scalar amplitudes showed that the first relaxation did not enforce the maximum principle. At intermediate depths the slice variance bound gives a stronger recurrence with exponent 1/3 in place of 1/4. For the corresponding construction, floor the velocity amplitude at epsilon, distribute geometric budgets, and use a zero-scalar wall strip before the final cutoff. The resulting mean profile has enough margin for the oscillations at every height. The new statement is in bounded.md. The exact exponent checks in python3 range.py give 6/11, 12/19 and 78/119 for ranks one to three. The general proof uses the geometric sums directly. Both versions of the relaxation remain distinct from solving the local advection-diffusion equation.
