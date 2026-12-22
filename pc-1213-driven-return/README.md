# PC-1213 · Fixed-power nonlinear return modes

Denis Titov · Independent researcher

Proposed partial result for [PC-1213](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1213), extending [#1885](https://github.com/OpenRSI-Foundation/physics-commons/issues/1885) to ordered evolution. The spatial array need not be periodic. There is no small bound on the nonlinear strength or uniqueness requirement. Power conservation, phase equivariance and a nonlinear exterior gap through the tested power are important.

* [Chiral drives](proof.md). A positive half-step block index $m$ forces at least $m$ orthogonal input rays returning at the tested phase, separately at zero and pi. A slowly tapered equation and a finite-dimensional odd-map argument allow nonsmooth gates away from zero.
* [Without chiral symmetry](loop.md). On a smooth loop of settings a difference of cut spectral flows gives a signed count of nonlinear return rays. The count is over the loop.
* [Continuous propagation](flow.md). Exponential influence gives compactness and localization for finite-time lattice flows despite an infinite output halo.
* [Examples](examples.md). A reflected optical walk with arbitrarily strong bounded Kerr coefficients and an explicit pair of distinct boundary indices for identical final bulk maps.
* [Review](review.md). Source comparison, failure tests and outstanding cases.

Run the internal checks with Python 3 and its standard library.

~~~sh
python3 -I -B check.py
~~~

[Output](checks.txt) tests the gates and inverse, both thresholds, periodic closure and escaping inputs. No checking program is specified. [Work log](log.md) and [selected technical record](trace.jsonl) accompany the proof.
