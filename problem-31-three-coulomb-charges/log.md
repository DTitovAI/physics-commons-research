# Selected technical record, 22 December 2026 UTC

* 16:21–16:23 UTC. Read the benchmark statement. The target was to find or exclude five nondegenerate equilibria with three charges. Wrote the critical-point relation in barycentric coordinates. Comparing R with a fixed multiple of the cube of the positive weighted sum led to a test for two planar minima on their joining segment.
* 16:23–16:25 UTC. A signed version of the curvature test showed adverse fourth-order behavior. It was discarded. The determinant identifies the sign of the critical level, which allows shifting that level to zero before inversion about the negative charge. This replaces the signed comparison by a comparison of two positive triples.
* 16:25–16:27 UTC. Checked the exceptional index, the zero-total-charge dipole and the collinear cases. Replaced the integral curvature argument by a local fourth-order expansion. Located four roots numerically for both sign types.
* 16:29 UTC. Produced decimal centers and rational cubes for two nonsymmetric examples. Both passed the official Krawczyk checks, four of four in each example.
* 16:30–16:35 UTC. Completed the written proof and checked the curvature and inversion identities on exact rational inputs. See the internal review for countertests.

The attached trace contains selected technical snapshots only. File times refer to modifications in UTC. Private information is omitted. The record does not include all searches or all intermediate edits. No external review is claimed.
 
## Reproducible operations

During exploration, Python with NumPy and SciPy ran the mixed.py and verify-units.py tests in the selected snapshots. The former tested a discarded signed curvature strategy. The latter located four approximate zeros in each of four trials. For the attached examples and independent stress checks, commands from the result folder were as follows, with the public test folder substituted for CHECKER.
 
    python3 -I -B boxes.py
    python3 -I -B CHECKER/check.py submission
    python3 -I -B stress.py

The checker reported valid, L0, score zero, 4+4 boxes. The series check covered 2197 triples. There were 74 tests of the inverted Hessian and a control omitting the level shift.

## Revision following the [public review](https://github.com/OpenRSI-Foundation/physics-commons/issues/5178#issuecomment-7961141698)

* 2026-12-22 UTC. The initial axial check missed a sign reversal. Substitution in the signed field reproduced the two left-gap zeros reported by the maintainer. The revision uses the reviewer's observation that only one gap can contribute. A convex sum of two squared ratios bounds that gap. Comparing the middle charge with the scaled far charge rules out exterior zeros whenever a gap contributes.
* 2026-12-22 18:16 UTC. Ran the four commands in README.md with the original submission and a separate directory for the box generator. The exact axial tests covered the reported example, its reflection, a tangency and 1,280 grid configurations. The stress output and box data matched the original files. The unmodified checker again certified four boxes in each example, L0 and score zero. It does not check the upper bound.
* The comparison in review.md records the three attributions from the public review, separately from the original source record. The original trace is preserved, including the superseded calculation. The revision is recorded here and in the additional test files.
