# Two sufficient regimes for the rigid-obstacle Signorini–Coulomb step

Denis Titov · Independent researcher · [PC-90176](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90176)

[Written proof](proof.md) · [Prior work and checks](review.md) · [Development notes](log.md) · [Selected technical record](trace.jsonl)

With $d=(\lambda+2\mu)/\mu$, the results cover all stated data at $0\le f\le 11d/5$, including the endpoint. They also cover all finite $f\ge0$ for rotationally symmetric geometry, clamp and data. No extra smoothness of the gap or reference slip is required. General nonsymmetric data at unrestricted friction remain outside the proof.

Run the following in this folder with Python 3.12 and NumPy. The Lean command uses a Lean 4.35.0 Mathlib environment on the search path. Check [Python output](checks.txt), [Lean report](lean-report.txt) and [hashes](SHA256SUMS). The checksum file omits itself.

~~~sh
python3 -I check.py
lean Bounds.lean
shasum -a 256 -c SHA256SUMS
~~~

The exact arithmetic part uses Python fractions. The remaining numerical tests are diagnostics. The continuum proof requires independent review.
