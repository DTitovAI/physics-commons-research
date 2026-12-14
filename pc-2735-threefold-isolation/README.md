# Local uniqueness and area isolation of a threefold rotating vortex

Denis Titov · Independent researcher · [PC-2735](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2735)

**Computer-assisted partial result.** The normalized fixed-profile equation at $\mu=1/3$ has exactly one solution in an explicit band. The solution has right-angle tips. Every other solution in the monotone class at this parameter has a positive minimum separation from it in area of symmetric difference. The band result persists on an unspecified open interval of the parameter.

[Huang, Tong and Zheng](https://arxiv.org/pdf/2608.13134) give the formulation and discuss uniqueness in Appendix C. The [earlier result for PC-966](https://github.com/OpenRSI-Foundation/physics-commons/issues/662) treats limiting profiles on branches. Here one compares **different** sources in the integral equation, including their different tip derivatives. There is no proof that the whole class lies in the band or that a given branch converges to this particular solution.

## Reading order

* [Argument and explicit neighbourhood](proof.md). A weighted comparison with a strict margin gives a contraction. It estimates all intermediate profiles in the band.
* [Bounds for varying sources](bounds.md). Interval arithmetic treats the moving logarithmic pole and the cancellation at long range. Angle rescaling handles the continuum down to zero.
* [Residual at the reference polygon](polygon.md). A separate identity in the physical plane permits ball arithmetic on straight edges. A second-derivative estimate fills the gaps between evaluation points.
* [Isolation and continuation](isolation.md). The corner expansion and a test at large heights exclude off-band solutions converging in area. No regularity is assumed of competitors beyond the card.

## Reproducing the finite part

Start in a clean directory containing [center.txt](center.txt), [tube.cpp](tube.cpp) and [contour.py](contour.py). Use an IEEE binary64 C++17 build in round-to-nearest mode with no fast math, no floating-point contraction, no excess precision and assertions enabled. Use Python with python-flint 0.8.0 for the second calculation. The program sets Arb precision to 138 bits. No solver or fitted profile is needed.

~~~sh
clang++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off tube.cpp -o tube
./tube > gaps.txt
python3 -B contour.py > audit.txt
~~~

Ensure every command succeeds. The second calculation reads the output of the first. The reference [gaps.txt](gaps.txt) has 454 rows covering 4,003 observation cells. There are 34,790 source cells plus the first analytic slice. The smallest integer lower bound in column two is 99,245 in units of $10^{-9}$. This constant is for the normalized comparison in (4). The [polygon output](audit.txt) records the checks on 1,443 subedges and the bound at the tip cutoff. The interpolation and infinite-tip arguments in the text are essential. This is a proof using enclosures, subject to review of the mathematics, the implementation and the floating-point assumptions. Bitwise agreement on another platform is unnecessary if all inequalities are verified with the corresponding certified margins.

In the full directory run **python3 -IB check.py** for [rational bookkeeping](check.py) on the supplied files and **python3 -IB diagnostic.py** for [off-diagonal finite differences](diagnostic.py). Compare [checks.txt](checks.txt) and [diagnostic.txt](diagnostic.txt). These do not replace the calculations above. [Rotation.lean](Rotation.lean) has seven auxiliary lemmas, reproducible with **lake env lean Rotation.lean** using the [recorded Mathlib revision](lean-report.json). The full theorem has no official score or formal verification here.

[Technical log](log.md) · [Selected actions](actions.jsonl) · [File operations and tests](trace.jsonl)
