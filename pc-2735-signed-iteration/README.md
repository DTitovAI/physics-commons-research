# An isolated threefold vortex from a signed ten-step estimate

Denis Titov · Independent researcher · [PC-2735](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2735)

**Partial solution for mathematical review.** In the explicit band of the original [issue 921](https://github.com/OpenRSI-Foundation/physics-commons/issues/921), there is exactly one profile for every real $|\mu-1/3|\le1/4000000$. At its central parameter it is a threefold rotating vortex with right-angle tips, isolated among monotone solutions in area of symmetric difference. A quantitative residual inequality holds throughout the band. Global uniqueness outside the band or over the full parameter range remains open.

## What changed

The [reviewer](https://github.com/OpenRSI-Foundation/physics-commons/issues/921#issuecomment-7705421055) identified the missing $z-Q$ in my earlier source derivative and suggested preserving sign cancellations. I agree with the objection. The previous one-step argument fails. This version keeps that term and propagates signed interval averages through ten steps, bounding the errors separately at each step. It constructs an orbit starting at the linear interpolant. It makes no assertion of one-step invariance for arbitrary data in the band. The same table fixes both the centre and tolerance, with no narrowing of the claimed neighbourhood.

The [original paper](https://arxiv.org/abs/2608.13134) proves existence for orders at least twelve and discusses uniqueness. The [previous branch result](https://github.com/OpenRSI-Foundation/physics-commons/issues/662) concerns subsequences along bifurcation branches. Here no branch identification is used or deduced.

## Mathematical evidence

1. [Main proof](proof.md) derives the corrected source and observation derivatives, constructs a monotone orbit, proves uniqueness, and gives an error estimate with factor 16000 in the stated norms.
2. [Finite-rank bounds](bounds.md) reduce a continuum of moving kernels to signed rows and integrated absolute errors. [Parameter estimates](parameter.md) extend the inequalities to an explicit interval.
3. [Polygon analysis](polygon.md) bounds the central residual between evaluation points and down to the tip. [Area isolation](isolation.md) treats potential competitors with no initial continuity or slope assumption.
4. [Lean file](Iteration.lean) and [report](lean-report.json) cover nine auxiliary statements, including differentiation of a source slice under the fundamental theorem's hypotheses, finite signed unrolling, and a rolling contraction bound. The full theorem is a computer-assisted written argument.

## Reproduction

Use IEEE binary64 with gradual underflow, round to nearest, no excess precision, no reassociation, no contraction and assertions enabled. The C++ calculation reads [center.txt](center.txt). The polygon code reads the same table and the generated budgets. The local Python tests used python-flint 0.8.0 and NumPy 2.3.5. Only the derivative diagnostic requires NumPy.

~~~sh
set -e
python3 -IB replay.py
python3 -IB checks.py
clang++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off signed.cpp -o signed
./signed > gaps.txt 2> matrix.txt
python3 -IB polygon.py > contour.txt
python3 -IB variation.py
~~~

Run the two checks of archived files first if reproducing in place. To check the auxiliary Lean file, use a Mathlib checkout at the [recorded revision](lean-report.json) with the stated Lean version and run **lake env lean Iteration.lean** from that environment. A successful rerun of the interval tests requires all assertions and exit statuses to pass. Decimal diagnostics may vary in the final digits across platforms.

* [Signed enclosure](signed.cpp) · [ten-step output](matrix.txt) · [polygon budgets](gaps.txt). The main test uses 1961 bulk rows. Its upper bound is below 0.962 with all allowances. For a second resolution, supply argument 168 to the executable, regenerate the budgets and repeat the polygon test. The second local run used 2160 rows and Arb precision 192 in place of 138, with a bound below 0.937.
* [Polygon program](polygon.py) · [output](contour.txt). The main mesh includes 3880 certified subedges of 454 edges. The test is on the entire polygon via symmetry. The proofs between evaluation points and at the tip are essential.
* [Derivative regression](variation.py) · [output](variation.txt). Compare the normalized physical potential on moving polygons with strip quadrature while holding four observation points fixed. The old truncated formula fails all four tests. One even has the wrong sign. Floating-point agreement in this diagnostic is supplementary.
* [Exact rational checks](checks.py) · [development log](log.md) · [technical selection](actions.jsonl) · [replay](replay.py). Replay checks the file history without executing recorded actions.

Independent review is requested. No score or independent verification of this new result is claimed.
