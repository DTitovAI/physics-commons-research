# Review notes and reproducibility

## Logical checks

- Lengths and frequencies are distinct roles. The positive representative convention is preserved under rounding at fixed depth. The smallest vertical wavenumber and the smallest unwanted frequency difference may both be extremely small.
- In the geometric induction the variation to $f=0,1$ is used only to disprove analytic identities. Those endpoint waves are not in the constructed flow.
- Pair interactions generating noncarrier modes are present. Only terms with nonvanishing unperturbed detuning are divided by a frequency difference. All later interactions with the correction are left in the residual. A corrector with small amplitude can have a fast time derivative, which is explicitly canceled in (10).
- The derivative energy estimate is on a fixed auxiliary torus after choosing a finite tree. Its constants need not be uniform in the number of leaves. The estimate uniform in tree depth is instead the earlier cubic flux bound in the resonant system. Interchanging these steps would require an additional argument.
- The prepared energy can increase with depth. The alternative stationary theorem controls both the extra force norm and its absolute modal power. It cannot establish an all-time result with an exactly single-wave force. Replicating a solution does not populate new Fourier modes or test stability on the larger domain.
- In the finite-time result, positive energy is removed by low sinks, not just stored there. It is a statement about Eulerian spectral flux. It need not follow the same identified parcels of energy over time.

## Local tests

Run `python3 -IB check.py` with NumPy. The file [checks.txt](checks.txt) was produced using NumPy 2.3.5. The geometric test uses 127 conjugate pairs with 63 triangles. It enumerates the physical pair sums and both output helicities. It found exactly 378 intended signed unordered couplings and a smallest unplanned frequency mismatch about $1.80\cdot10^{-8}$. Substitution in the pressure-projected advective form gave maximum complex modal work error below $5\cdot10^{-16}$. These floating-point checks are diagnostics. They are not a rational bound on all frequency differences. The two rounded lattices illustrate why a coarse grid can fail.

The large-depth calculation uses integer arithmetic with a common denominator $49^d$ and tracks the aggregate powers on a one-dimensional set of radii. For the depth-2200 check it verifies exactly both conservation laws and an unfinished power below $10^{-9}$. It does not instantiate a depth-2200 wave array or integrate the full partial differential equation.

[Power.lean](Power.lean) checks local conservation, the variance, a square-root majorant, the contraction factor and the stopped power budget. Use `lake env lean Power.lean` in the Mathlib version in [the report](lean-report.json). The Lean statements concern scalar lemmas only. No formalization of the full construction is asserted.

[Selected technical record](actions.jsonl) contains construction notes, source identifiers, file versions and test records. `python3 -IB replay.py` verifies the recorded versions in memory, their final files and the Lean source digest. It does not run commands stored in the record, repeat the mathematical review, or verify external priority.
