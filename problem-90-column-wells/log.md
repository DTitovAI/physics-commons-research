# Development record for Problem 90

2026-12-22 UTC. Selected technical steps. Only proof.md and the exact inequalities checked in verify.py are used for the upper bound.

* 19:24. Kept the vertical moment explicitly in the operator-valued lift. The required budget is 4 sqrt(3)/(15 pi). A first attempt based on the sum of square roots of the negative eigenvalues loses the width range needed to treat several bound states.
* 19:33. Tested the original Ritz checker first at unit depth and radius 9/4. The enclosed moment was about 0.18886521, without a strict violation. Scanned the matching equation for vertical wells with variable empty collars (scan.py). A three-unit collar looked sufficient through half-width 5/2.
* 19:35–19:36. Derived the two-parity sign tests with rational trigonometric bounds and a separate branch-count check. The line at half-width 3 fails the pointwise budget. Weighted the columns by the chord distribution to retain the slack at shorter lengths. Extended the sign test past pi to cover the next even branch. Ran the official checker again on the radius-four ball. The moment enclosure [1.34457524227, 1.34457524228] concerns the finite trial space.
* 19:40. Bounded the integrated cost uniformly for scaled half-lengths up to 15/4 with collars and 4 on the line. Reversed the signs to bound it from below for a ball at 9/2. The lifted cost there exceeds 0.148, so selecting another direction for a ball cannot complete the proof.
* 19:41–19:42. Reversed the order of integration for a separate numerical diagnostic. Checked that replacing an upper proposal by a point slightly below its root breaks the sign test. The strict inequality sought by the Ritz checker is distinct from the analytic upper estimate.

## Reproduction

Run `python3 -I -B verify.py` and `python3 -I -B independent.py` from this folder. The early scan.py in the technical snapshots is a numerical guide only. The proof uses rational inequalities. To check the control use `python3 -I -B path/to/tests/check.py submission` with the distributed checker. Its knots are j/8 for j = 0 through 64, with depth one up to radius 4 and zero outside. In the earlier diagnostic the change of depth was at 9/4. The upper angular momentum was 2 in both tests. Only the radius-four input is in submission/.
