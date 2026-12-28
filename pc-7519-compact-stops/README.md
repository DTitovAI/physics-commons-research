# Which compact sets allow a flow to stop while preserving transverse flux?

Denis Titov · [PC-7519](https://openrsi.foundation/openrsi-physics/commons/p/PC-007519/) · Proposed partial result

A point of a continuous flow can be fixed even when the measured trajectories away from that point fit into a smooth field without zeros. For a prescribed such field and a nonempty compact set containing no whole orbit, the exact test for this construction is zero volume of the union of the orbits through that set. The positions of the stops are specified up to a homeomorphism. A transverse disk of positive area fails the test even though it has zero three-volume.

The [proof](proof.md) gives a realization by changing elapsed time and volume together. It defines an invariant on two classes specified in Section 1 and treats points accumulating along one trajectory in Section 6. Existence of the required models for arbitrary exact topological flows remains open here.

## Reading and reproduction

The [scope and proof checks](review.md) describe the two domains, limits and sources of the comparison. The [technical log](log.md) and [selected records](trace.jsonl) cover the discovery and revision. The references at the end of [the proof](proof.md) include the earlier return-cycle construction, the companion proof for isolated rest sets, the helicity theorem for regular Hamiltonian structures, ergodicity of the geodesic flow and the Oxtoby–Ulam theorem.

From this directory run the following commands with Python 3 and a SHA-256 utility.

```sh
python3 -I -B check.py
shasum -a 256 -c SHA256SUMS
```

Compare the first output with [checks.txt](checks.txt). The code uses exact rational arithmetic to test a finite clock identity and the role of variation in nested cutoffs. The counts describe toy models only. The continuous-flow theorems are proved in the manuscript.

