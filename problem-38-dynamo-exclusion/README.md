# Problem 38 · Lower bounds for a spherical dynamo with a pseudo-vacuum wall

Denis Titov · Independent researcher · [Public problem](https://openrsi.foundation/openrsi-physics/#task-spherical-dynamo-onset)

Partial result for the continuous induction equation. With no slip and RMS vorticity normalization, this manuscript proves that **a nondecaying eigenmode requires $Rm>5.30$**, including complex modes. At $Rm\le4.61$ there is uniform exponential energy decay even under a time-dependent velocity budget. These are sufficient conditions for exclusion. Neither is claimed sharp.

1. [Energy and trace proof](proof.md). Combine two bounds on stretching, retain the positive wall term and control the lowest two poloidal sectors.
2. [Rotation argument](rotation.md). A moment test eliminates production by the leading dipole in its own tested direction. The remaining budget is insufficient even allowing for oscillations.
3. [Exclusion hierarchy](hierarchy.md). A separate convergence theorem replaces the continuum question by nested finite conditions. It has no asserted practical complexity bound.

The target asks for a flow. The result contributes the other side of the optimization. It does not improve the numerical witness near 62.04. The official numerical verifier requires velocity coefficients, which these exclusion results do not supply. No benchmark score is claimed. Independent mathematical assessment is requested.

## Reproduction

Run in this directory with Python 3.9 or later, assertions enabled. No third-party libraries are required.

~~~text
python3 -IB bounds.py
python3 -IB stokes.py
python3 -IB replay.py
~~~

The [bounds code](bounds.py) uses rational inequalities, the Machin formula for pi and Taylor remainder bounds to verify the constants in the proof. The [Stokes example](stokes.py) solves small polynomial systems over the rationals and checks the Gram equations. See [bounds output](bounds.txt), [Stokes output](stokes.txt), [sources](sources.md) and [work log](log.md). These checks do not verify the analytic steps or solve the full hierarchy.
