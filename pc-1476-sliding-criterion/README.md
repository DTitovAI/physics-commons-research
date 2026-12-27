# PC-1476 · Strict multipole shifts at a specified derivative cutoff

**Partial result for [PC-1476](https://openrsi.foundation/openrsi-physics/commons/p/PC-001476/).** A conditional criterion for strict invariance of specified derivative readings. The polynomial space and the chosen cutoff are inputs. The choice of a physical leading action remains open.

* For homogeneous derivatives, test for a pure power of a complex linear form in a projected layer. The finite stopping degree is sharp. The exceptional codimension gives a measure of prevalence at fixed layer size.
* For mixed operators test truncated exponentials in the simultaneous projection. A finite extra shift can be exponential. Positive dimension is decisive.
* For isotropic dipoles the full Hessian admits only affine strict shifts, while every harmonic shift preserves the integrated action modulo a divergence. In this local setting every nonzero scalar constant-coefficient quadratic spatial action with constant shifts in $d\ge2$ has infinitely many shifts modulo divergences by Section 6.

See [proof and sources](proof.md), [scope checks](review.md) and [technical record](log.md). Run `python3 -I -B check.py` in this directory and compare with [the expected output](checks.txt). No external packages are used. The computer checks are examples. Independent review is requested.
