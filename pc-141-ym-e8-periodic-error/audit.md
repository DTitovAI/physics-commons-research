# Internal checks and scope restrictions

These are mathematical consistency checks and model calculations. There has been no independent expert verification of this submission.

## Transfer and normalization

* Test rescaling all steps by any $c>0$. The numerator with an insertion has the same total degree in $c$ as its matching denominator. The ground reading divides the diagonal by $\Lambda_0^r$. Using a vacuum-normalized slab with a raw transfer would violate this check.
* A translated, reflected product is first a single slab with the specified internal steps. Equation (1) places a reflected copy of that entire slab beyond a separate positive gap. The copy costs more temporal extent. For any fixed compact configuration this is eventually available in a large enough box. There is no claim for supports that occupy an arbitrary fraction of every period.
* Reflection includes link reversal and the prescribed component involution. For native Wilson observables the fields in Construction.lean have fixed local stencils with translation and continuity identities. The star operation in LatticeFields.lean must be carried through the cut. The fixedPeriod field of FixedPointReturns in FiniteVolume.lean refers to separated configurations on the original family. Its domain supplies neither the elongated cylinders nor high finite differences in the period. No claim about their existence is imported.
* Re-centering each measurement independently would set the marks to zero artificially. The auxiliary subtraction in (1) is fixed at the base reading. All subtractions in the prescribed word are carried over as well, including in a measurement at a different period. Different physical centerings require a separate comparison of coefficients and lower moments.

## Attempts to falsify the bounds

* The three-level control in section 1 disproves an extrapolation from a single transition to arbitrary spectra. Diagonal cancellation for a time difference alone does not control products.
* The squared norm for the certificate uses one top vector. Replacing its probability by the limiting mass of a merged cluster is incorrect. The family in (8) attains the resulting ambiguity even with bounded insertions. Counting a single finite-mesh eigenvector and counting vectors at a limiting atom need not agree.
* In the replica case a cloud of many tiny probabilities can escape to $x=1$. The proof retains that mass and requires positive limiting purity. For equal probabilities on a growing number of levels the limiting support can be just $1$. A simple finite top can also be arranged by raising the first weight slightly. The isolation argument then cannot start.
* One cannot infer convergence of scaled differences from convergence of the unscaled readings. The amplification in section 2 grows with $M$ for the short stride. The replica alternative has long periods and can require resolving small partition ratios.
* With a single support point the degree-zero polynomial is one. At a limiting rank drop the last needed positive-definite Gram matrix has dimension equal to the number of distinct support points. No higher-rank inverse at that limit is used.
* Only a multiplicity greater than one leaves possible ambiguity in (8). A nonvanishing bound does not by itself prove disagreement.
* In (10) the positive floor for $Q_j$ and strict upper bound below one for $D_j$ must hold on a full mesh tail at fixed physical volume. A measurement at one mesh cannot justify the ordered limit. The signed difference at the outer step must still be controlled for the entire generating set.

## Reproduction details

[levels.py](levels.py) checks 648 two-level examples with growing amplitude and five three-level examples. [filter.py](filter.py) checks 105 rational regulators, 1,110 certificate instances and five isolation examples including (10). It tests nonunit step normalization, repeated excited probabilities, both strides and nonzero slab lengths. [limits.py](limits.py) checks the single signal and its square exactly, then samples collisions of multiplicities 2, 3, 5 and 11, 288 active and spectator cases using a two-dimensional compression and 36 polynomial tail evaluations. All examples are auxiliary controls. They do not supply the physical Wilson estimates.
