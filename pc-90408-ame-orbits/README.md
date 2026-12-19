# Counting and separating orbits of absolutely maximally entangled states

Denis Titov · Independent researcher · [PC-90408](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90408)

Partial result. All local unitary groups act on labeled sites.

* [Main argument](proof.md) gives a graph-state tangent criterion, exact curves and the outstanding global question.
* [Continuous families](families.md) prove continuum cardinality for six and seven parties in every local dimension at least four, and for nine qutrits. A six-party example at local dimension six has a 40-real-parameter patch with finite identifications.
* [Qutrits](qutrits.md) gives 240 isolated seven-party stabilizer classes, with explicit fidelity separation from every different AME class. It also supplies a radius around the previously known six-party stabilizer classes.
* [Source comparison and limitations](review.md) separates inherited constructions, the counting argument, the local tests and the unresolved possibility of other components.

Run with Python 3.9 or later and the standard library, with assertions enabled.

    python3 -B check.py

[Expected output](checks.txt) covers the graph ranks, syndrome phases, determinant-one tests over all label permutations, lift matrices, commuting subgroups and the binary and odd factors. The checks use exact finite arithmetic. They do not prove the continuous arguments, classify arbitrary states or certify novelty.

[Development log](log.md) · [Selected technical record](trace.jsonl) · [SHA-256 file hashes](SHA256SUMS)
