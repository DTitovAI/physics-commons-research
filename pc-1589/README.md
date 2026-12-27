# PC-1589 · Smooth symplectic reduction to an autonomous Hamiltonian near the entire parabolic orbit at infinity

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001589/) · [Proof](proof.md) · [Internal audit](review.md) · [Work log](log.md)

**Proposed full solution.** I obtain an autonomous one-degree-of-freedom Hamiltonian by a smooth, phase-periodic slice-symplectic change, keeping the phase clock fixed. The physical perturbation is divisible by the fourth power of the transverse coordinate on a strip. Averaging all transverse jets with the radial momentum as parameter leaves a flat error. A Hamiltonian deformation removes that error exactly by integrating the incoming and outgoing pieces in opposite time directions. A logarithmic bound on the integrated linearization gives polynomial bounds for every fixed derivative order, so the two transport integrals extend smoothly even at unbounded momentum-to-distance ratios.

The result addresses the smooth local form in the card. It does not assert an analytic change, integrability along a global return or the same conclusion for arbitrary perturbations of total degree four.

## Sources

[Garrido, Martín and Paradela, Parabolic saddles and Newhouse domains in Celestial Mechanics, Lemmas 2.1–2.2, equations (2.1)–(2.3), Proposition 2.3 and §3](https://arxiv.org/pdf/2411.02761#page=9) · [Remark 5](https://arxiv.org/pdf/2411.02761#page=10)

## Reproducibility

This is a proof-based question marked for expert verification. There is no official checking program. From this folder, run the following with Python 3.9 or later using only the standard library.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Compare the concatenated output with [checks.txt](checks.txt). The exact coefficient test goes through transverse order 20 in an example and detects a wrong clock sign. Independent arithmetic tests sample the turning estimates, a primitive and a failure of the argument without transverse divisibility. The all-orders claim rests on the proof.

[Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS). The technical selection includes timestamped work notes, draft texts, computation and comparison records, code and outputs. Some actions, searches, intermediate versions and outputs are omitted. Personal information and local environment identifiers are excluded. This record is partial.
