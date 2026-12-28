# Internal audit of PC-629

**Revised scope.** Partial result on selected observables in a specially prepared sector. Approach to equilibrium of the general gas and the dominant ergodic component question remain open. See the [review that prompted this revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/10651#issuecomment-8134761758).

I have reclassified the result as partial. The summary now identifies the exact decoupling, phase dispersion and spatial averaging. I also added a bound on the persistent density mode, including the freely drifting centre of mass. General equilibration and the dominant ergodic component remain open.

This is an adversarial check by the same research workflow. No third-party validation is represented.

## Scope compared with the card

The [catalogue question](https://openrsi.foundation/openrsi-physics/commons/p/PC-000629/) permits a specified-ensemble construction as an alternative to establishing a large ergodic component. The prepared sector gives only an example of phase dispersion and spatial averaging for selected observables. The card specifies neither a dimension nor hard reflecting walls. The example uses two dimensions and periodic boundary conditions. A typical three-dimensional fluid, the limiting equilibrium weight of the preparations and convergence of the entire velocity law remain outside this result.

| Requirement | Where checked |
|---|---|
| One stable attractive pair law with no site potentials | (3), (4), all intersite and intrasite contacts in Section 3 |
| Fixed positive density, fixed specific energy on an interval | $N=2m^2$, $L=40m$, (5), (7) |
| Genuine preparation on the same energy surface | Full set of free coordinates in Section 4, including the collective modes and the block sums |
| Macroscopic deviation already present throughout the sample | (8) and Section 5, with three order-one separations |
| Comparison values on the equilibrium shell | Full-shell concentration in Section 2 and the beta law in Section 7 |
| Late time and large volume | (2) and the final fixed-time argument in Section 7 |
| Persistent obstruction to global relaxation | Section 8, a low-speed cutoff |

## Attempts to invalidate the proof

1. **Hidden constraints from paired energies.** With $M/2$ fixed block sums, the law would be singular. There are $M/2-1$ independent sum variables and $M/2$ differences. Including $2M$ internal angles, $M$ angular momenta and $4M$ center coordinates gives $8M-1=4N-1$ variables. Shrinking some windows affects the weight of the preparation, not this dimension. The conditional proof uses only the two-dimensional spread of each site's energy difference and angular momentum.
2. **Escaping the interaction windows.** A zero-frequency translation may be unbounded in time. The separation argument uses only adjacent differences, then lift distances for all other images. The observation argument keeps the common translation at arbitrary time. It is only in the fixed-time limit that the translation divided by the box length is dropped.
3. **Mass and counterterm.** For the positive particle at $j$ the four neighbors each contribute $-2\kappa(C_j-C_k+X_j)$ after cancellation of the reference offsets in the sum. Its partner contributes $-[W'(r_j)-8\kappa r_j]X_j/r_j$. The net internal acceleration is $-\nabla W$. This direct force derivation agrees with the energy reduction. The small-box program also sums all particle pairs by periodic distance without using the graph for the force computation. An intentionally omitted counterterm creates a detectable discrepancy.
4. **Singular angles or resonant tori.** The two turning points have distinct radial accelerations and both circular coordinates have smooth inverses. Removing the inverse-square correction would set $\lambda=1$ and make the two-frequency Jacobian singular. Rational frequency ratios at particular sites are harmless for (10), which integrates a smooth two-dimensional frequency density. The thermostat is absent. The initial angular density is essential in the stated Fourier estimate.
5. **Residual center order.** A standing wave with all velocities along one axis could invalidate the directional claim. The carrier instead has nonzero energy density and its velocities visit a regular polygon in each short block. This step requires spatial averaging. A single tagged particle need not lose its carrier contribution.
6. **Confusing a time average with a late-time reading.** Integrating by parts in frequency gives a conditional single-site mean at the specified time. Concentration then uses independent blocks at that time. Pairing a site with its opposite half precludes counting the sites as independent. Interpolation of the actual observables uses the bounded degree on the preparation. The statement makes no assertion for a supremum to infinite time at fixed size.
7. **Circular equilibrium comparison.** On the entire energy surface there need not be an ordered array. Equation (4) controls even crowded states. The force variance identity can be recovered by expanding $0=d^2\mathbb E(\dot U)^2/dt^2$ and using stationarity. It is crucial that the term with the Hessian has coefficient four. Kinetic anisotropy uses only spherical symmetry at fixed positions, and spatial contrast uses conditional exchangeability. The explicit low-speed obstruction rules out identification of the limiting one-site law with a Maxwellian.
8. **Coincidence with earlier work.** [Li's result](https://github.com/hancheng-li/physics-commons-pc-629/blob/c0d1c2c766c7d7f940892cf94d70b141f859bd42/proof.md) controls density harmonics on a growing interval by independent translations. Such translations of separated groups would not by themselves change a global velocity-direction histogram. Here the initial imbalance and its decay occur in velocity statistics with permanent intersite forces. The single-site phase mixing estimate has direct precedents cited in Section 9. The contribution claimed is the pair-potential construction and the shell comparison with uniform time control. No exhaustive priority claim is made.

## Computation

The rational program checks conservative inequalities. The Cartesian program compares energy, forces, a Hessian contraction, the angular equations by finite differences, and the initial signals on one small periodic square. A second finite example uses actual orbits at five times. These computations are reproducible diagnostics. All limit claims depend on the analytic estimates in [proof.md](proof.md).
