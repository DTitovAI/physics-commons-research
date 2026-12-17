# Temperature observations on moving contours

Denis Titov · Independent researcher · [PC-90220](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90220) · Partial result

A temperature field restricts a hidden velocity difference to motion along isotherms. A conditional variance on each isotherm offsets part of the apparent growth of that motion. Under the explicit geometric budget in Sections 1 or 6, past measurements on sufficiently fine spatial and temporal grids determine the velocity with a weighted Lipschitz estimate. The regular intervals may be separated by episodes containing critical levels.

[Proof](proof.md) · [Development and comparison with #2248, #2344 and #2460](log.md) · [Internal checks](review.md) · [Selected technical record](trace.jsonl) · [Checksums](SHA256SUMS)

Use `python3 -IB check.py` with NumPy (tested with 2.3.5). Compare [output](checks.txt) up to last-place floating point differences. Run `lake env lean Contour.lean` in Lean 4.35.0 with matching Mathlib to repeat the three [auxiliary checks](Contour.lean). See the [report](lean-report.txt). The card calls for expert review. The unrestricted uniqueness problem remains open here.
