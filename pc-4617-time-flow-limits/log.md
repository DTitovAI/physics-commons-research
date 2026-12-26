# Work log · PC-4617

26 December 2026 UTC. [Selected technical events](trace.jsonl) carry timestamps.

1. Compared the question in arXiv:2512.24469 with time-window rescaling in arXiv:2007.01333 and the cutoff kernel in arXiv:2602.24221. Located the 2025 dissertation entry in the Johns Hopkins index. The repository returned HTTP 403 for the item and bundle listing, so direct comparison remains unavailable.
2. Matched the full path marginal and the unit-step kernel by keeping identical resolved coordinates. At a fixed cutoff the last reachable noise gives a two-time triangular minor. Its minorization cannot be assumed uniform under vanishing noise.
3. Reused the earlier path representation in arXiv:2111.03666 and the multiple-kick expansion in the linked fixed-amplitude calculation. Counting paths by a horizon-dependent constant was insufficient. Weighted the loss at every descent separately and summed the resulting geometric product. This supplies both a joint characteristic-function test and an obstruction from the first endpoint.
4. Separated lag two from later dyadic lags in the boundary covariance. Compared polynomial coefficients by two constructions using `python3 -I -B check.py`. All 40 path cases, seven two-time minors and 36 ordering examples passed. The normalized product test at depth five passed at tolerance 1e-10. See [checks.txt](checks.txt).

The record combines selected session search queries, source metadata, technical notes, file snapshots and check runs. Some queries relate to both spatial and temporal aspects of the same cascade literature. Some searches, intermediate work and outputs are omitted. Personal details and local environment identifiers are excluded.
