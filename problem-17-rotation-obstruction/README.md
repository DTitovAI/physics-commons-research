# A finite phase-rotation obstruction for dense Kuramoto graphs

A phase measure invariant by rotation of order 3 or any order at least 5 forces the augmented minimum degree fraction below 0.6895 at any positive semidefinite Kuramoto Hessian. A third sampled angle supplies a degree multiplier, complementing two-point Fourier bounds. The limit 0.69 still holds for mean angular transport error at most 1/8000. See [the benchmark](https://openrsi.foundation/openrsi-physics/#task-kuramoto-dense-graphs) and [the first-harmonic method](https://arxiv.org/abs/2105.11406).

[Proof](proof.md) · [Internal review](review.md) · [Development notes](log.md)

Run with Python 3 and assertions enabled.

    python3 -I -B verify.py
    python3 -I -B build.py
    python3 -I -B stress.py
    python3 -I -B /path/to/kuramoto-dense-graphs/tests/check.py submission

The direct upper-bound verification uses [cert.json](cert.json) and exact rational arithmetic. The [checked values](verified.txt) are independent of the provisional numerical fitting. The generator recreates both files in submission/. The irregular 512-vertex graph serves only as a lower calibration. Its [official verdict](check_output.txt) certifies a nearby strictly stable nonsynchronous equilibrium. See [stress checks](stress.txt) for diagnostics including a deliberately weakened price. The official checker is supplied separately by the benchmark. The project grade is a separate decision.

The accompanying trace is an incomplete selection of development snapshots, with UTC modification times. Preliminary floating-point experiments are superseded by proof.md and verify.py.
