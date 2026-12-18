# Work record for PC-14454

18 December 2026 UTC. OpenAI Codex assisted with literature search, derivation, drafting, implementation and internal checks. The [technical selection](trace.jsonl) records source metadata, calculation milestones, file versions and test results. Intermediate versions are superseded by the final files.

1. Read the public card and the literature on exponent extraction, repeated saddle points, asymmetric velocities, domain-wall counting and operator spreading. The first joint source extraction attempt lacked a reader package. Repeated it with the available scientific runtime. Checked the earlier spectral comparison of PC-5710.
2. A single propagator can have a diminishing peak. Changed to parity on a half-line, implemented as a local spin by a change of variables. Reduced the Fock trace to two projections and a positive weighted tail. The conjugate Hamiltonian exchanges directions.
3. Compared with higher-order quantum walks and multicritical fermion edges. Replaced a possible direct interference estimate by the shifted exponential moment, using positivity of the whole tail to obtain a matching lower bound. Retained its small prefactor for the moderate-deviation estimate.
4. Constructed two tunable velocity extrema by canceling an arcsine moment. Checked the inside of the cone, fixed-height widths and sensitivity to inhomogeneous placement.
5. Tested whether an exterior rate can exist without pure-power asymptotics. Implemented two directed lanes with compensating wires, markers and conserved switches. A deterministic block-length sequence yields the marginal logarithm. Compared with random-circuit and weak-link models in [review.md](review.md).
6. Ran `python3 -I check.py` and `lake env lean Bounds.lean`. Added an opposite-sign control for the shift and a direct test of the circuit moment. Repeated the Python calculations. The [results](checks.txt) include 36 exact velocity pairs, 48 spin traces and 430 control sectors.
7. Rechecked claim scope and searched for earlier submissions. The circuit counterexample and the isospectral Hamiltonian result have different assumptions. Both await independent review.
