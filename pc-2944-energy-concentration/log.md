# PC-2944 work log

13 December 2026, UTC. Interactive AI-assisted written research. The [guide](README.md) lists sources and reproduction commands.

- Checked the public catalog and prior Physics Commons issues. Reviewed the deterministic mean theorem and the later law of large numbers for velocity flips. They have different noise or observable assumptions.
- Derived both quadratic drift corrections, retaining the neighboring transpose term for bond rotations. For fluctuations, tested the time average of the fourth tensor against its own evolution. The initial input is the total energy norm. A pointwise-in-time estimate on every site's fourth moment is unnecessary.
- Checked that the double commutator and the neighbor commutator recover a rotation of adjacent momenta with coefficient equal to spring stiffness. Keeping a sum of squares over all sites avoids a factor growing with ring length. Averaging over nearby partners gives the bound in (14).
- Separated the norm of the linear-in-frequency test correction from the Hilbert–Schmidt bound for the higher terms. Compared deterministic and Brownian moments through order four. Accounting for the norm of a squared test gives the threshold exponent six.
- Checked both caveats in the [scope note](scope.md) using a standing wave with almost synchronized phases and a rare random total energy.
- Ran the common generator, curvature and elimination checks. Seven bond commutator identities, 100 four-slot identities and 2,450 scalar or planar fourth-power comparisons passed in exact arithmetic. Six auxiliary Lean lemmas compiled.
- Anonymous access to the formal package instructions required authentication. The result is a written proof for mathematical review without a complete Lean submission or an official score. The [technical selection](trace.jsonl) contains relative-path technical actions and results. Local identifiers have been removed.
