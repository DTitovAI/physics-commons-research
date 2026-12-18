# Sources, scope and attempted falsification

## Context

The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13823) asks for a polynomial-time classical estimator from a gate list and full separability after every controlled gate. No general structural characterization is proved here.

* [Yoganathan and Cade, The one clean qubit model without entanglement is classically simulable](https://arxiv.org/abs/1907.08224) discuss product eigenvectors and efficient sampling. The proposed general conclusion cannot be used as an input here.
* [Mansell, Reopening the one clean qubit case of a semi-grand challenge](https://arxiv.org/abs/2611.05046), §§3, 5 and 6, supplies a counterexample to a canonical representation used in that line of argument. In particular, Eq. (4) switches the direction of control and Eq. (9) already evaluates the trace on the padded family. Our example with a switch and repeated bipartite interactions generalizes the direction change. The simulation does not rely on constructing a canonical prefix eigenbasis.
* [Stahlke, Quantum interference as a resource for quantum speedup](https://arxiv.org/abs/1305.2186), §§II–III, develops path importance sampling and interference costs. [Pashayan, Wallman and Bartlett, Estimating outcome probabilities of quantum circuits using quasiprobabilities](https://arxiv.org/abs/1503.07525) give related absolute-weight sampling and negativity bounds. These principles precede this solution. We combine a cyclic contraction on an individually selected control wire with a branch-dependent update of the remaining one-site gates. The trace boundary saves two mixing gaps per wire in the bound. The bias calculation is a direct consequence of unitarity and stopping before an expensive split.
* An earlier use of ordered boundary records in [PC-12567](https://github.com/OpenRSI-Foundation/physics-commons/issues/3082) suggested retaining the whole ordered list seen by one subsystem. Here the cyclic order and complex weight have to be preserved. No independence theorem for random walks is invoked.

The comparison with the dated sources and public issue catalogue is a search for overlap. It cannot establish priority. Independent evaluation of this combination of conditions and the strength of the resulting class would be useful.

## Internal review

**Branch-dependent directions.** The switch is the first label. In the zero branch the remaining cheap controls are the first register. In the one branch they are the second. The five-wire calculation checks both. For the original three-wire circuit the enumeration of all paths reproduces the four prefix traces. The larger test has nonzero real and imaginary parts, so a routine returning a fair coin would fail.

**Changing bases.** Counting a single gate coefficient as a transition is invalid when there are intervening gates on the same wire. The test forms the full local word between interactions, carrying the prefactor around the trace to the last interaction. The two-state recurrence was compared with exhaustive paths and a separate dense basis-vector propagation, including 35 small random circuits. Random circuits are algebraic tests of the trace identity without a separability assertion.

**Sensitivity and finite precision.** Squared-overlap proposals can assign very small probabilities to terms of non-negligible amplitude. Sampling a whole word according to the absolute product keeps the multiplier bounded. The written bit-cost proof uses upward rational envelopes and exact compensation. The demonstration uses complex floating point, ordinary pseudorandom draws and small tolerances. It does not implement that bit-cost proof. It checks 105 additional stopped estimates by enumeration and includes a seeded sampling example.

**Why this remains partial.** The cancelled-pair family has product eigenbases at every step and a large second moment for the direct path estimator. Removing adjacent inverse pairs defeats this example. The test addresses the inference from separability to this estimator's cost. It gives no lower bound against other simulators. Degenerate spectra, ineligible wires and costly branches remain possible. Lean checks auxiliary scalar relations over the rationals. Both the complexity analysis and the promise argument are written proofs.
