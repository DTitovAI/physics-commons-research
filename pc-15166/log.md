# Research and verification record

All times below are UTC on 2026-12-29. The [technical selection](trace.jsonl) contains timestamped public-source metadata, exploratory input and output, draft text and verification events. It omits some searches, commands, drafts, errors and intermediate output. Personal details and private paths are excluded. It is a partial record. The older two-weight proof and its separate record are linked in [sources.md](sources.md).

* 15:09–15:12. Checked the catalogue, public solution register and related submission texts. The original question has two assertions. The earlier gap-filled construction already addresses the two-order packing case. A common linear side comparison fails at $(4,6,24)$ in both problems.
* 15:12–15:17. Compared single-corner and polygon estimates. Explored weights by clipping the polygon of feasible choices for the ten contact multisets. Tested the sign corrections for sides whose perpendicular foot is outside the segment. An early illustrative run of `trial.py` exited on an inadmissible example after several valid cases. That exploratory script plays no role in the certificate.
* 15:17–15:22. Reduced a high-degree vertex to triples by cancellation of the two copies of a diagonal. Checked all receiving positions. Centering the linear weight relation alone failed at the all-middle contact in several profiles. Tested the zero-sum quadratic bias and selected coefficient 0.003. Derived a divided difference for the two most similar orders.
* 15:22–15:28. Implemented the unbounded parameter split and the signed tests, including repeated types. For coverings tested the simple area criterion, then the boundary loss for changed small cells. The latter supplies the order-13 case.
* 15:28–15:36. Compared the formulas against a second implementation using Arb. Reviewed the earlier tables, recorded the small-order limitation, and repeated the main test from the fixed arithmetic source. An initial local test harness looked for the certificate from the wrong working directory. The included harness reads it from this directory.

## Reproduction and results

1. `python3 -I -B check.py`. All branches passed. There are 1,636 distinct-order and 376 repeated-order packing boxes in the small-order comparison. There are 128 continuous intervals for the large-$n$ part of $(13,n,n)$. The rest of that covering family uses 143 direct integer checks. See [full output](checks.txt).
2. `python3 -I -B crosscheck.py` with python-flint 0.9.0. All 328 selected profiles and 2,700 alternative contact triples passed. The local loss test for $(12,12,100000)$ passed.
3. `python3 -I -B stress.py`. Removing the bias failed the test for $(1,1,1)$ in zero-based indices at $(4,6,24)$. Reducing the grid scale to $10^{20}$, moving the angular cutoff to 0.83 and changing the subdivision reproduced the proof with 2,287 packing boxes.

No computed point sample establishes the strict comparison at a limiting equality. That step uses the analytic factorization in [certificate.md](certificate.md). The theorem is offered for specialist review.

