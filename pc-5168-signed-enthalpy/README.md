# PC-5168 · Compressing gas clouds and signed enthalpy at vacuum

**Denis Titov · Independent researcher · Partial result**

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5168) · [Comparison and free boundaries](proof.md) · [Countably many compressions](clouds.md) · [Expanding flows and measurements](rarefaction.md)

The [main application](clouds.md) is an explicit class of bounded initial data for which the global solution is unique among **all** bounded physical entropy solutions. Infinitely many compressions can accumulate at time zero. In particular the supremum of the compressive slope can be nonintegrable in time, and for $\gamma>3$ density can have infinite local variation at every time. For $\gamma=3$ one can start a dimensionless unit time before each cloud's minimum radius, with arbitrary clock scales in the ordered family. The general question including arbitrary shocks is left open.

## Method and checks for a reader

1. Continue the enthalpy with negative values outside the gas. Only its positive part determines the reference density. The additional cost of placing mass in the reference vacuum controls the mismatch in momentum there. The reference need not solve unforced Burgers in empty space.
2. Check the moving collars on both sides of a gas cloud. Their two velocities match the adjacent motions. In (9) the squared residual is at most $9h|B|/D_c$. The resulting square-root cost is integrable uniformly in the retained scales.
3. The logarithmic amplification in (10) must be paid for by the mass of the omitted clouds. The separate perturbation estimate also pays for added mass in the collars. This distinction is important for errors in observations.
4. For the expanding class, the symmetric comparison in (12) controls a forecast by initial integrals of mass and momentum. The error order for a cell mesh is sharp uniformly down to the initial time.

## Literature and scope

* [Cheng, Faile and Krupa, Section 1.6](https://arxiv.org/pdf/2601.01349) discusses uniqueness in the Glimm–Lax setting. The physical-vacuum examples here address the sufficient-conditions direction of the broader PC question. They do not settle that paper's general open problems.
* [Ghoshal, Jana and Wiedemann, Theorem 1.4 and conditions (1.4)–(1.7)](https://arxiv.org/pdf/2103.16560) establish weak–strong uniqueness under conditions that include control of inverse mollified density, an exterior Burgers equation and a time-integrable one-sided bound. Here the signed extension pays for residual acceleration in the exterior. In the infinite example no time-integrable one-sided bound for the reference velocity is possible even inside the gas. The competitors in this submission have the physical bounds of PC-5168. No general comparison of the two solution classes is implied.
* [Sideris on affine motion in physical vacuum](https://arxiv.org/pdf/1512.03288) gives the classical three-dimensional context for affine free-boundary dynamics. The one-dimensional pulse formula here is derived directly. The point of the construction is the comparison with unrestricted bounded competitors for countably many independent scales.
* [Chen on vacuum and rarefaction stability](https://people.maths.ox.ac.uk/chengq/preprints/vacuum/index.html) and [Feireisl and Kreml on multidimensional rarefactions](https://arxiv.org/pdf/1402.2526) give important antecedents for the expanding case. No priority is claimed for the favorable relative energy sign of a rarefaction.

The signed comparison, the treatment of a nonintegrable compression rate by omitting short clocks and the measurement estimate are proposed for review. The scope of the novelty comparison is the cited literature.

## Reproduction

Use Python 3 with its standard library. For Lean use the Mathlib revision recorded in [lean-report.json](lean-report.json), supplying the source path from that checkout if necessary.

~~~sh
python3 -IB check.py
python3 -IB diagnostic.py
lake env lean Gas.lean
~~~

[Exact algebra](check.py) and [output](checks.txt) · [Differentiation and quadrature](diagnostic.py) and [output](diagnostic.txt) · [Ten Lean lemmas](Gas.lean) · [Log](log.md) · [Selected Codex calls](actions.jsonl) · [Technical record](trace.jsonl).

These checks concern the ingredients indicated in the log. The full estimates, existence and uniqueness are written arguments. No registered verdict or score is claimed.
