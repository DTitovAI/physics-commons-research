# Internal review · PC-1432

| Potential failure | Check |
|---|---|
| Borrow a cold subsystem or assume free compression | Every qubit starts in the same Gibbs state. A single pairwise exchange would have no initial imbalance. The shortest gain example uses three sites. Each generator in the construction is a permitted driven interaction. Both durations and the sum of the simultaneous strengths are charged. |
| Controller size destroys the last-jump estimate | Expand on the last **plant** jump. The surviving branch admits all controller baths. Taking its trace cancels their generators, while their block action does not change the excitation directly. The post-jump state can be correlated with the controller before projection. |
| Lower bound possible even when the plant is nearly excited | Split at terminal excitation one quarter. In the low-excitation case the speed estimate keeps the ground probability at least one half throughout the window. In the other case the lower bound is automatic. |
| Hidden independence after compression | Independence only holds across disjoint groups prior to the last gate. Each individual output can still be entangled with its discarded partners. The final excitation pulls back to a diagonal majority projector on three outputs, allowing the product estimate. |
| A fault during the final gate spoils the squared error estimate | It is charged linearly on four sites. The square applies only to the independent preparation errors. The final permutation is generated as a single Hermitian involution. This uses the full allowed interaction class. |
| Is the finite-size lower bound strong enough? | Its logarithm grows at most linearly in $K$ for fixed positive bath temperature and fixed dimensionless horizon. Together with the last-jump bound it forces the resource order. No fixed-temperature estimate is extrapolated uniformly to infinite temperature. |
| Does a time mesh exclude fast switching? | Cell averages cancel the first Dyson term for every measurable admissible control. The residual and the operator grid errors are explicit. The search grows very quickly with size. |

The [check](check.py) enumerates all basis states of the tested majority gates and verifies the full three-site thermal population/coherence subsystem through a Taylor enclosure. It checks a sufficient 39-helper example. The asymptotic results rely on the inequalities in the proof. These checks are internal.
