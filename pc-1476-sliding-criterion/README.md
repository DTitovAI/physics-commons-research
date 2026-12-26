# From a multipole group to its extra shifts

Proposed full answer to [PC-1476](https://openrsi.foundation/openrsi-physics/commons/p/PC-001476/) in the local continuum setting. The input is the polynomial shift space. The output is a decision at each derivative cutoff, including the first allowed order. This avoids assigning one universal cutoff to anisotropic theories.

* For homogeneous derivatives, test for a pure power of a complex linear form in a projected layer. The finite stopping degree is sharp. The exceptional codimension gives a measure of prevalence at fixed layer size.
* For mixed operators test truncated exponentials in the simultaneous projection. A finite extra shift can be exponential. Positive dimension is decisive.
* The kernel for a scalar quadratic action modulo divergences is treated separately. Boundary and finite-volume conservation questions require additional data.

See [proof and sources](proof.md), [scope checks](review.md) and [technical record](log.md). Run `python3 -I -B check.py` in this directory and compare with [the expected output](checks.txt). No external packages are used. The computer checks are examples. Independent review is requested.
