# PC-6138 · Fixed weak tails in the plane

Denis Titov · Independent researcher

1. [Statement, hypotheses and geometry](proof.md) · Sections 1–2.
2. [Two-variable quadrature and the continuum cut](comparison.md) · Sections 3–4.
3. [Compactness, disk estimates and almost minimizers](shape.md) · Sections 5–8.
4. [Source comparison and internal checks](review.md).
5. [Development log](log.md) and [selected technical records in UTC](trace.jsonl). The Markdown files linked above are the final version.

## Reproduce the numerical checks

Use Python 3 with NumPy 1.26.4 and SciPy 1.13.1. From this directory run the following with assertions enabled.

    shasum -a 256 -c SHA256SUMS
    python3 -B check.py
    python3 -B shape.py

[check.py](check.py) tests the angular margins, counts defects in finite disk patches of a triangular lattice, integrates over a hexagon, tests small affine deformations and checks (11) by using the same quadrature on both sides. See [sample output](check.txt).

[shape.py](shape.py) tests the homogeneous disk integral, the logarithmic coefficient, the local layer factor, annular inertia, a flat cut versus its displacement and the distant-satellite example. See [sample output](shape.txt). Floating-point output may vary in its final digits.

These scripts are diagnostics. The result rests on the analytic arguments and requires mathematical review.
