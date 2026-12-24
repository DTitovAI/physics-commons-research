# YM-E4 · What the force can detect

**Partial result for expert review.** Read [the statements](proof.md), [prior work and attempts at falsification](audit.md), then parts [I](1-transfer.md), [II](2-lanes.md), [III](3-endpoints.md), [IV](4-match.md), [V](5-static.md) and [VI](6-sharpness.md).

* For four-dimensional periodic defining SU(3) Wilson loops, the simultaneous scaling at side lengths proportional to the coefficient of the ordinary plaquette trace gives a perimeter exponential. It yields zero cutoff Creutz force. This excludes a set of scalings from a positive answer to E4.
* For normalized continuum rectangles with separate positive spectra, there is a sharp error threshold for the further static limit at a prescribed order of tangency of the potential. The examples are abstract. They give no disproof of confinement.
* The existence of a positive limiting static force in the required regime and the Yang–Mills existence and mass gap problem remain open here.

## Local checks

Use a standard Python 3 installation with assertions enabled in this directory.

~~~sh
python3 -I -B transfer.py
python3 -I -B paths.py
python3 -I -B endpoint.py
python3 -I -B sharp.py
~~~

[Transfer](transfer.py) tests finite positive trace identities with a gauge projection on a two-link sign model. [Paths](paths.py) enumerates the routing and checks low-bit dependence and usage bounds. [Endpoint](endpoint.py) checks group normalization, separated arrays and exact Dirichlet energies against sine sums. [Sharpness](sharp.py) checks the dominant atomic part of the transition on two time sequences, including the extra time test. Background and infinite-tail errors are treated in the proof.

[Recorded output](check_output.txt) · [development summary](log.md) · [selected snapshots](history.jsonl) · [verification runs](trace.jsonl) · [file manifest](SHA256SUMS).

No official checking program or independent expert verdict is claimed. The argument for the Wilson model is analytic. None of the programs simulates the four-dimensional gauge measure.
