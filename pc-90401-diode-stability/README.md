# Quantitative rigidity of nearly optimal Josephson diodes

Denis Titov · Independent researcher · [PC-90401](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90401)

The proposed limit and finite-cell uniqueness agree with [issue 3667](https://github.com/OpenRSI-Foundation/physics-commons/issues/3667). This submission adds a cell-size-independent stability inequality, the forced shape of the physical forward peak and the limiting local contact measure. The cost estimate applies to arbitrary feasible near-optimal arrays.

Start with [the physical theorem](physical.md) and [cell stability](stability.md). The [qualitative bound](proof.md) and its [interpolation proof](interpolation.md) supply the needed inputs. Read [the internal audit and source comparison](review.md) for overlap and dependencies.

For the numerical inequalities run `python3 -B check.py` with Python 3.12 and python-flint 0.8.0, without external input. [Expected output](checks.txt). Interval endpoints may print with different radii. The last tests are diagnostic. No automated verdict on the theorem is claimed.

[Work log](log.md) · [Selected technical record in UTC](trace.jsonl) · [File hashes](SHA256SUMS)
