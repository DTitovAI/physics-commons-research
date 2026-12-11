# Entanglement depth of competing states in the orthogonal-dimer stack

Denis Titov, independent researcher. AI-assisted post-freeze partial result for OpenPhysics Problem 98.

At $g=0.63$ and $h=0.09$, any state distinct from the dimer singlet product with energy at most its energy must have entanglement depth of at least seven dimers in some layer of any periodic box with even sides at least eight. Each dimer is a pair of physical spins. Interlayer correlations can be arbitrary. For even planar widths at least six and even height at least eight, the depth requirement is six. The [proof](proof.md) gives an energy witness whose negative sign certifies the depth from in-layer observables. It also treats arbitrarily long incoming paths. The unrestricted three-dimensional ground state at the target is open.

## Reproduce the result

Use Python 3.12 with NumPy, SciPy and SymPy and a checkout of the repository at this revision. Keep the sibling directory `problem-98-mixed` for its published integer Gram routine. From this directory run

```sh
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -B verify.py /tmp/problem98-seven-replay.json
python -B crosscheck.py
```

The first command reads the [rational weights](weights.json), enumerates the graphs, checks the exact coefficient totals and certifies each matrix sign. The [reference report](checks.json) lists all 84 graph types, 3,284 planar blocks and 73 vertical intervals. Positive residual margins can differ across numerical libraries. The second command reconstructs the graph types on four physical tori, checks an analytic spin bound and a small noncollinear example directly from Pauli matrices, and rejects deliberately altered coefficients. [Cross-check output](crosscheck.json)

The [research log](log.md) records the two successive attempts, the comparison with prior work and the difference between the asserted theorem and the benchmark's unconditional certificate format. Original text is offered under CC BY 4.0 and original code under the repository's Apache-2.0 license.
