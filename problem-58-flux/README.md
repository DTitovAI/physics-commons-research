# Problem 58 · A radial cost for a steady whole-space flow

**Partial result for mathematical review.** If a nonzero solution exists, outward transport and the exterior velocity–vorticity cross product must obey a quantitative lower bound. Its thin-level form rules out velocities decaying like $r^{-2/3}$ even with a factor $(\log r\log\log r)^{1/3}$ and arbitrary fixed prefactor. The original problem assumes only convergence to zero and finite Dirichlet integral. We do not obtain the decay assumption from these.

* [Proof](proof.md) gives the necessary bound and localizes it in head-pressure bands.
* [Summation](shells.md) gives the velocity criteria, extensions to averages and directional trade-offs.
* [Variable cutoffs](capacity.md) allow some exceptional regions. [Limit of the product test](sharpness.md) explains the exponent using incompressible test fields outside the PDE class.
* [Sources and scope](sources.md) compare the conditions to prior work.

## Local diagnostics

Run the following commands in this directory. The last uses a Lean 4.35.0 environment with Mathlib as recorded in the [local report](lean-report.json).

~~~sh
python3 -IB check.py
python3 -IB replay.py
lake env lean Bands.lean
~~~

[The numerical check](check.py) tests signs in three localized identities on a smooth stationary solution with nonzero advection and curl terms. Use $u=(e^y,1,x+ye^y)$ with pressure $-5.5$. Direct substitution gives $\Delta u=(u\cdot\nabla)u$. The solution is used only inside a compact cross-section per unit periodic length. It fails the global decay assumptions. Compare [output](checks.txt). [Lean](Bands.lean) checks eight finite algebra and order statements, including the cost constants, disjointness and finite summation. The analytic proof is outside these checks. No official Lean submission or score is claimed.

[Development log](log.md) · [UTC technical selection](actions.jsonl) · [File reconstruction](replay.py).
