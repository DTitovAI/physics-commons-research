# A short proof of the four-equilibrium bound for three Coulomb charges

For any three distinct sites and nonzero real charges, at most four isolated zeros of the Coulomb field can occur. For collinear sites the isolated count is at most two. A barycentric curvature comparison bounds the number of planar nonsaddles. Inversion on a shifted level handles mixed signs, and a winding count handles the saddles. See [the benchmark](https://openrsi.foundation/openrsi-physics/#task-maxwell-equilibria) and [Gabrielov, Novikov and Shapiro](https://arxiv.org/abs/math-ph/0409009).

[Proof](proof.md) · [Scope and internal review](review.md) · [Development notes](log.md)

**Revision of [issue 5178](https://github.com/OpenRSI-Foundation/physics-commons/issues/5178).** The [maintainer](https://github.com/OpenRSI-Foundation/physics-commons/issues/5178#issuecomment-7961141698) identified a sign error in the collinear case. The corrected Section 6 allows two zeros in a single gap. Sections 1–5 retain the original independent argument. The [attribution note](review.md#comparison-after-submission) compares the scope with the earlier results attributed to Kintali, Moran and Cordella, and Uyar through that review. We claim no priority.

The proof is self-contained apart from standard calculus, analytic implicit functions and elementary planar degree. The two submitted examples certify sharpness. The official checker counts disjoint boxes and gives no score for four points with three charges. Its output field named level is distinct from any project grade.

From this folder run the following in Python 3 with assertions enabled.

    python3 -I -B axis.py
    python3 -I -B stress.py
    python3 -I -B boxes.py
    python3 -I -B /path/to/maxwell-equilibria/tests/check.py submission

The last command uses the unmodified public benchmark checker supplied separately. Compare the [axial regression tests](axis.txt), [checker output](check_output.txt), [box generation](boxes.txt) and [identity checks](stress.txt). The generator rewrites submission/configs.json deterministically. The proof needs no numerical solver. The original development trace is a selection of technical snapshots with file modification times in UTC. It is incomplete. Its original Section 6 is superseded by the corrected proof. The revision is documented in log.md.
