# PC-15163 work log

25 December 2026, UTC. Times below are rounded down to the minute. See the selected technical record for individual events. This narrative summarizes mathematical decisions.

* 09:33–09:34. Compared the posted problem with Marshall and the later survey. Used a bounded edge parameter. Factored out the common determinant to obtain two positive factors over the simplex volume expectation. Tested coefficients and the difficult ideal endpoint.
* 09:35–09:36. The general beta moment tail decayed too slowly at $m=5$. Separated a vertex region there and used the general estimate at larger $m$. Tested subdivisions and corrected a power in the exploratory derivative tail. Replaced floating estimates with fixed-grid outward enclosures and rational comparisons. The full check used python3 -I -B pc-15163/check.py. It certified 133 intervals and a tail cutoff at dimension 80.
* 09:37. Further search for a proof in the remaining dimensions.
* 09:46–09:47. Recomputed the polynomial evaluations without rounding, checked direct coefficient sums and the beta integrals, and wrote the proof. Reviewed low-dimensional attribution, the angle factor and the sign of each truncation.
* Before release, the proof directory is tested again by running python3 -I -B check.py. The complete verification output is in checks.txt.

The source list is in proof.md. Technical excerpts include exploratory work that has been superseded. Use check.py for all claimed bounds. No official test program is listed.
