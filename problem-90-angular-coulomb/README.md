# The sharp semiclassical constant for an angular family of Coulomb fields

**Partial result for [Problem 90](https://openrsi.foundation/openrsi-physics/#task-frontier-lieb-thirring-3d).** For every bounded measurable nonnegative periodic profile $a$, the potential $\mu-2b/|x|+a(\phi)/\rho^2$ has a sharp first Riesz mean bound with explicit positive remainder when an angular channel reaches the threshold. Here $\rho$ is distance to the axis and $\phi$ is azimuth. The proof also permits a specified class of extra repulsive perturbations. Arbitrary potentials and the unrestricted kinetic bound remain open.

- [Written proof](proof.md) · [Sources and scope](sources.md)
- [Rational checks](check.py) · [Results](checks.txt). Run `python3 -IB check.py` with Python 3.9 or newer, standard library only. This certifies the compact range of the integral estimate in Section 6.
- [Four nonconstant angular tests](samples.py) · [Results](samples.txt). Run `python -IB samples.py` with NumPy. These finite sections test the normalizations and supply no proof assumptions.
- [Auxiliary Lean statements](Twist.lean) · [Local report](lean-report.json). Run `lake env lean Twist.lean` with the versions in the report.
- [Work record](log.md) · [Selected technical actions](actions.jsonl) · [Version replay](replay.py). Run `python3 -IB replay.py` to check the file history in memory.

The spectral argument requires independent mathematical review. No official checker score is claimed.
