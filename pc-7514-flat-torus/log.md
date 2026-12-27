# Technical record for PC-7514

All times refer to UTC on 2026-12-26. The adjacent trace contains selected source retrievals, development notes, proof versions and tests with their timestamps. It is a selection, with private material omitted.

* 10:52–10:53. Read the public problem and checked Q1 of Chen, Liu and Saloff-Coste and the counterexample of Colbrook. A spectral-gap substitution alone fails. Work with the reciprocal quotient on a unit periodic cube. Average entropy on equal translates of a finite grid.
* 10:53–10:55. To bound the constant from the other side, use a box average in all stencil directions. Duplicating coordinate axes avoids a singular derivative measure when one segment is removed. Compare with the value at the bottom corner of a cell. Use a separate circle argument for skew examples.
* 10:56. Split normalized arrays according to their range. For ranges below the inverse squared resolution use the gap and Taylor curvature. Above this threshold a unit path gives a positive energy bound, so rounding to finitely many amplitude levels is justified.
* 11:06. Exploratory minimization on a periodic 90 by 90 mesh used angular frequency shells 1, 3 and 4. The resulting trial was rounded to rational coefficients. The search is unnecessary for verification. Exact Fourier products through degree 20 gave an entropy lower estimate above 0.3991 and an upper quotient below 0.474. A coarser decimal in a draft did not suffice for that last comparison. Added both rational checks.
* 11:09. Added an independent finite version of the segment deletion identity with five directions on 36 points. Run `python3 -I -B check.py`. The file checks.txt gives the output. It does not attempt the general exhaustive list.

The public comparison checked the problem catalogue, listed contributions, submission titles and bodies, the published question, AIM and the cited trial. The search was not exhaustive.

## Scope revision · 2026-12-27T00:21:08Z

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/8956#issuecomment-8101478176). Arbitrary-precision enclosures for computable metric data. Evaluating the general construction at a useful resolution remains impractical. The general list gives no new evaluated numerical interval for a particular torus. The special half-gap branch and the small triangular check are separate from that enumeration. Section 7 credits AIM pull request 223 for the previously established triangular bound. The original check program was rerun and matched checks.txt. Earlier entries and the technical selection document the original version. This revision supersedes the original scope.
