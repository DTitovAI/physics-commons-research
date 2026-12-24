# The central plaquette of a four-dimensional Wilson cube

[PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-C9](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C9/) · Partial result

Read [the theorem](proof.md) for the signed boundary comparison and its limits. The four parts cover [reflection cuts](1-cuts.md), [the central six faces](2-center.md), [a periodic estimate](3-periodic.md) and [finite constants and a limitation](4-finite.md). The [audit](audit.md) distinguishes coupling and volume limits and identifies the sources.

In the defining SU(3) convention with weight exp(b times the sum of real traces), the central mean is within order 1/b of the periodic mean uniformly in side, with two different one-sided coefficients given in (A). The thermodynamic limit at every fixed sufficiently large coupling is still at issue.

## Reproduction

Use Python 3.9 or later with its standard library in this directory.

~~~sh
python3 -I -B geometry.py
python3 -I -B certificate.py
python3 -I -B walk.py
~~~

* [Geometry](geometry.py) checks diagonal cuts on vertex cubes of sides 5 and 6, rooted noncommutative words and orientations for all 24 ordered triples of four axes, and the four-link incidence count.
* [Certificate](certificate.py) expands the linear identity using rational arithmetic, tests every principal minor for two feasible lists of moments, and checks the signed coefficients and exponent balance.
* [Walk](walk.py) tests the sign convention of the degree-two lattice Laplacian, the walk decomposition and the half-walk convolution at finite times.

See [the outputs](check_output.txt), [technical checkpoints](log.md), [recorded replays](trace.jsonl) and [file digests](SHA256SUMS). These scripts are limited algebra and geometry checks. The analytic estimates require proof review.

Text and data under CC BY 4.0. Code under Apache-2.0.
