# Development record · 15 December 2026 UTC

The [technical selection](actions.jsonl) preserves timestamped research notes, local text operations with their inputs and resulting hashes, and selected program runs with outputs. It is a normalized redacted selection. It omits local identifiers and is not a full session export. Note times are recording times. [Replay](replay.py) reconstructs all other files in memory and compares them byte for byte. It does not execute commands in the record.

* Compared the public problem, the reported threshold for the existing construction, the boundary convention in Luo et al. and the Maxwell modes. The insulating-exterior argument does not directly apply.
* First tested the strain estimate against a separate direction-gradient estimate, using inversion for the modulus. Dropping the positive wall trace led to an exploratory bound around 4.23. Keeping this term and estimating the dipole and quadrupole projections raised the energy bound to 4.61.
* Tried a rotation test for real modes. Pairing the real and imaginary dipoles individually makes the leading rotation cancel even in the complex case. The higher dipoles appear in two bounds, so their cost had to be combined. The necessary squared coefficient then falls below 0.700 whereas its actual value exceeds 0.720. The resulting mode exclusion extends to 5.30.
* Developed the polynomial two-tail estimate and a common velocity constraint by an exact Stokes solve. Tested a singular 4-row Gram matrix and a second mixed-degree example. No complete level of the feasibility hierarchy was solved.
* Read the benchmark instructions and rechecked the public issue and catalogue comparison. Commands and limits of the computations are in [README.md](README.md).

The most sensitive review points are the wall term in (2), the real projection in (7), the orthogonal use of velocity in (9), and the two limits in the hierarchy.
