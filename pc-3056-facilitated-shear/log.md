# Work log, 11 December 2026

Read the public task and the previous six-zone result in issue 448. That result already demonstrates a change of structural activation barrier at a matched equilibrium barrier distribution. We pursued an arbitrary finite hierarchy with a tunable leakage cost and a counterfactual event fraction that stays the same under the rewiring.

Used the established reachability fact for a hard East process to construct paths from arbitrary excitation configurations and a low-equilibrium-temperature bottleneck. The resulting two-sided bound applies to the time integral and to a fixed $1/e$ threshold. An elastic two-slip example tests whether the result survives an actual interaction in the shear mode.

The code computed equal full histograms of outgoing coordinate rates and checked detailed balance independently for both input choices. The same integrated shear time was obtained from the full spin generator and a separate killed-chain equation. A first local run used an integer operation unavailable in Python 3.9. We replaced it with a standard population count and reran the entire suite. Exact path enumeration for lengths 1 through 8 verifies the predicted finite examples, including the soft-barrier saturation. The theorem for arbitrary fixed length follows from the written comparison inequalities.

[Recorded numerical output](verification.json) · [Redacted activity](trace.jsonl)
