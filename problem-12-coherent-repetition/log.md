# Work log · Problem 12

All dates below are in UTC. The accompanying technical record gives selected commands, outputs, file revisions and intermediate calculations. Scientific question from the public OpenPhysics-Bench card.

## 2026-12-15 · initial exploration

* Checked the project catalogue, public issue titles and the benchmark's rules. Read about finite symmetric inputs in Agarwal et al. and Huang et al. This project concerns a different question, the reach of product-letter repetition. My PC-250 work suggested comparing affinities. Its classical preprocessing criterion concerns a key rate and cannot be applied as a channel-capacity assertion.
* First tried a Gaussian and squeezed-signal heuristic. It did not provide a competitive verified lower bound. Switched to exact finite Bloch calculations. The exploratory commands in the local work directory were python3 qc.py, python3 sc.py, python3 formula.py, python3 pol.py (scientific Python). No optimized input files were used.
* For equal-weight tests, direct eigensystems suggested transitions near 0.11270166 and 0.11407774. Candidate limiting pairs converged to one another on the short axis. A meridian pilot suggested an allowance of 0.15 times the squared output determinant-coordinate difference could cover the shift in the minimizing Chernoff parameter. This numerical observation is only a guide.
* Rewrote the complement's root using the receiver's two-dimensional support. The second angular harmonic in the complement has a nonnegative coefficient. For coplanar letters, eliminating the quartic for the average determinant coordinate yielded a corner bound. The second threshold reduces to a cubic. Checked a pure binary construction with small rational tilt, then sought a uniform obstruction even for varying letters.
## 2026-12-15 · extension and final checks

After the fixed-label result, tested whether quantum superpositions could evade it. A flag-filter route left a dependence on reference-vector separation. The derivative of the matrix logarithm applied to the actual marginal factors out the squared sine of the angle exactly. A uniform lower comparison of the coherent marginal with the incoherent one was unsafe in the rank-three case. Instead, integrated the small-eigenvalue subspaces by charging their inverse weights to the parameter intervals where an eigenvalue is below one half.

For arbitrary priors the two overlaps must be compared at the same parameter. The exploratory commands python3 var.py and python3 simp.py tested the sign and factored the support term. A hyperbolic derivative estimate and four rational polynomial checks gave (P1). This permits priors arbitrarily near zero or one. Formula (S1) is sufficient and not expected to predict practical lengths.

The exact runs python3 verify.py, python3 uniform.py and python3 identity.py passed. The first two outputs are archived, and the symbolic run checked the three support formulas as well as the quartic reduction. The numerical run python3 stress.py checked 3,000 pairs at 17 parameters, 160 coherent block examples and a near-cancellation mask. The nonzero sign in the positive examples is certified by exponent inequalities. No entropy underflow test or official checker score is used.

The record uses operation times for saved edits, file modification times for exploratory snapshots and recording times for research notes, all in UTC. It is a selected technical record with private details removed, not a complete raw session export. The early estimates and scripts are exploratory. The final files are the versions to review.
