# PC-141 · YM-D8 · Ward stress and curvature square

[Statement and proof guide](proof.md) · [Comparison and limitations](audit.md) · [Development record](log.md)

This is a **conditional partial result**. At unit separation, the radial coefficient of the curvature square in its product with the physical stress is $2/\pi^2-bu^2/\pi^2+O(u^3)$. The trace coefficient is $-2b^2u^4/\pi^2+O(u^5)$. Here $u$ is the measured coupling and $b$ the positive one-loop beta coefficient. The target is a selected coefficient comparison on separated configurations. The comparison does not settle the entire [block](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D8/) or the Yang–Mills existence and mass-gap problem.

1. [Inputs, scalar line and trace normalization](1-inputs.md)
2. [Scale step and two-sphere argument](2-flux.md)
3. [Exterior bounds and projected product](3-product.md)
4. [Annulus and length generator](4-trace.md)
5. [Independent conventional reading and scheme conversion](5-comparison.md)

## Reproduce the local checks

Run from this folder with Python 3 and its standard library. Leave assertions enabled.

    python3 -I -B axes.py
    python3 -I -B flux.py
    python3 -I -B flow.py
    python3 -I -B scheme.py

Compare [outputs](check_output.txt). These verify finite projection, Wick signs, sample formal flow identities and finite changes of variables. They do not verify the analytic hypotheses or constitute expert review. [SHA-256 manifest](SHA256SUMS) covers the other files.

Text and data are released under CC BY 4.0 and code under Apache-2.0. External works retain their own terms.
