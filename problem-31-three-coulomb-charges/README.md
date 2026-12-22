# Maxwell's problem for three point charges

For any three distinct sites and nonzero real charges, at most four isolated zeros of the Coulomb field can occur. A barycentric curvature comparison bounds the number of planar nonsaddles. Inversion on a shifted level handles mixed signs, and a winding count handles the saddles. See [the benchmark](https://openrsi.foundation/openrsi-physics/#task-maxwell-equilibria) and [Gabrielov, Novikov and Shapiro](https://arxiv.org/abs/math-ph/0409009).

[Proof](proof.md) · [Scope and internal review](review.md) · [Development notes](log.md)

The proof is self-contained apart from standard calculus, analytic implicit functions and elementary planar degree. The two submitted examples certify sharpness. The official checker counts disjoint boxes and gives no score for four points with three charges. Its output field named level is distinct from any project grade.

From this folder run the following in Python 3 with assertions enabled.

    python3 -I -B stress.py
    python3 -I -B boxes.py
    python3 -I -B /path/to/maxwell-equilibria/tests/check.py submission

The last command uses the unmodified public benchmark checker supplied separately. Compare [its output](check_output.txt), [box generation](boxes.txt) and [identity checks](stress.txt). The generator rewrites submission/configs.json deterministically. The proof needs no numerical solver. The development trace is a selection of technical snapshots with file modification times in UTC. It is incomplete. Its exploratory computations are superseded by proof.md.
