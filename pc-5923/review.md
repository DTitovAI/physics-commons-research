# Internal scope and adversarial review

This is an internal mathematical review. No external verdict is asserted.

## What is being claimed

A partial result for the driven open class in [PC-5923](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5923). The class is a magnetized, externally and randomly stirred, longitudinal kinetic system with active charge, continuous exchange, and weak elastic deflection. Condition (5) requires fast replacement relative to the plasma frequency. No conclusion on self-generated electromagnetic turbulence in closed material follows. In particular there is no claim of a universal velocity exponent or of collision-independent entropy production by the elastic collision operator.

| Requested feature | Check in the [manuscript](proof.md) | Restriction |
|---|---|---|
| Coarse graining, source and scales | §§1–2, 7. Space and ensemble average, cycle phase and stationarity, charge continuity and current | Parallel forcing, nonzero bath rate, sufficient mixing condition (5) |
| Preparation memory | (6)–(8), comparison of arbitrary bounded thermal initial envelopes with the stationary response | Loss and replenishment aid forgetting. No vanishing-loss limit |
| Entropy prediction | §§5–7. Rearrangement, entropy budget, matched-energy example, dynamic cost | No exclusion of every conceivable extra constraint |
| Evolution and relaxation | (7)–(10), measurable finite histories, mode error, exact transverse rate | Nonlinear rate is a bound. The comparison kernel alone has an error floor |
| Fast tail | (1), (11)–(14), both sides of a stopped-process comparison | Fixed parameters first, no finite-speed extrapolation |
| Heating and irreversible budget | (15)–(19), local mean subtraction and charge response | The sink remains the open reservoir. Fine collisional production vanishes |
| Test | [Numerical comparisons and analytic checks](tests.md) | Numerical checks concern bulk moments, field response and asymptotic ingredients separately |

## Attempts to break the argument

1. **An imposed waveform could remove field feedback.** In (2) its zero-mean part obeys Gauss with the instantaneous charge. The reservoir current repairs continuity. The momentum test after a new independent launch shows the induced field cannot vanish for almost every history. The imposed part supplies energy. The parallel distribution is free to change.
2. **A rare collision could change the optimizing path.** The chance of a scatter during a short packet of width $O(1/S)$ is $O(1/S)$ conditionally on that packet. Its tilted cost after including the mark probability is $O((\log S)^c/S)$. Deflections outside the packet matter at leading order for the constant in (1). Keeping only aligned paths for the upper bound would give no bound on the other paths. The weight in §5.1 concentrates on the poles while its spherical mean stays close to one.
3. **Waiting through unproductive periods.** Deleting the ordinary contribution in (13) would substitute $e^{r+\nu}$ for $e^{r+\nu}-1$. A check with the angular weights is included in [tail.py](tail.py). For the lower bound even at $\nu=0$ the strictly positive escape rate guarantees a finite stopped comparison. The $R^2$ union bound loses only a logarithmic cost.
4. **One common field for many particles.** All one-step bounds condition on past fields and allow the next field to depend on the current packet. Only the area law for the new mark and the tagged jumps need independence. Directional isotropy after a deflection is used up to an error $O(1/S)$, since bounded later accelerations can bias that direction. Only the stationary ensemble and the long-time average along the iid drive are asserted.
5. **The ratio test can miss a wrong normalization.** A preliminary pulse test had $12$ in place of $24$ in the transform. The replacement follows by integrating $6s(1-s)$ directly and checking the zero-frequency limit. The final [test](stress.py) checks six frequencies against quadrature and an absolute event probability. A second control deliberately drops the eighth mode factor of the Poisson solve.
6. **Heating could be injection or just a bulk drift.** The energy observable subtracts the bath input and the field drain is separate. The independent bound using entropy allows even a different translation of every local velocity distribution. Turning off the drive preserves uniform $M$, for which all net heating vanishes. The tail formula requires $A>0$.
7. **Which small limit is safe?** For fixed $r$ satisfying (5), coupling a finite history then removing the cutoff commutes with $\nu\downarrow0$. Setting $h=0$ first would change the problem. Even the comparison recursion would then have a geometric number of full independent kicks at $\nu=0$, with an ordinary exponential rather than the finite-duration cost. Indeed the axial moment generating series is finite exactly where $q\,\mathbb E e^{tZ}<1$, and diverges at a finite $t>0$. Equation (1) instead gives finite moments of every exponential order. This is why the impulse approximation is confined to bulk observables.
8. **Numerical sensitivity.** The simulation is independent of the truncated bulk recurrence. A JavaScript port of the same particle discretization and seeds reproduced the displayed C++ values. This last comparison only checks arithmetic and implementation. The very small induced field required the separate deterministic test in [tests.md](tests.md). The small-field and large-speed tests do not constitute an empirical measurement of the stationary far tail.

9. **Normalization of charge and field energy.** A draft paired a kernel integrated against $dx/L$ with a differential equation written for $dx$. The integrated coupling is $\lambda$, while the local coupling in (2) and the energy denominator is $\kappa=\lambda/L$. Correcting this changed the linear-response diagnostic and the raw field energy, leaving the particle acceleration, bulk results and speed-tail argument unchanged. The prior small pointwise estimate on field energy was invalid. The bound in §7 now uses stationary current, density control and the transverse energy floor. A manufactured harmonic checks the grid normalization against Gauss. A paired thermal ensemble measures the small self-work balance, with residual sampling and discretization errors.

Priority for specialist checking is (11)–(13) in the moving angular region, followed by the physical scope of the reservoir and the entropy identity (19).

## Revision of the coarse entropy balance

The original (19) had a plus sign. With the minus sign, concavity of entropy by itself does not suffice. The revised argument uses two convexity gaps and excludes equality in the first using positive drive work. The controls in [entropy.py](entropy.py) check both contributions on discrete laws and distinguish the two signs. They do not test stationarity or prove the continuum assertion. The earlier technical records refer to the original derivation. For the revised derivation see [§6.2](proof.md) and [log](log.md).
