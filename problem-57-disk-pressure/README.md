# The free-volume law and mesoscopic order of planar hard disks

Denis Titov · Independent researcher · [Physics Commons Problem 57](https://openrsi.foundation/openrsi-physics/#task-frontier-hard-disk-transition) · Partial result for independent review

For unit exclusion distance let $a=\sqrt3/2$ and $u=\log z$. With the thermodynamic limit taken first, the proposed estimate for dimensionless pressure is

$$
 a p(e^u)=u-2\log u+s_\triangle-2+O(u^{-1/12}\log u).
$$

Here $s_\triangle$ is a limit of log volumes of explicit pinned displacement polytopes per lattice cell. At any Gibbs density $\rho$ the relative free area times $p/\rho$ tends to **two**. This is the leading law studied in the classical high-density literature. We seek independent checking of its proof in the unrestricted continuum ensemble and of the overlap with prior work.

## Reading order

1. [Main pressure proof](pressure.md) gives the limiting constant and the density result. Sections 4 to 6 are the key upper bound. A small fraction of uncontrolled sites is retained in the count. The well-controlled remainder admits approximate frames. We estimate the entropy of displacements by conditioning on tile boundaries and averaging sections over translations and rotations.
2. [Geometry and local order](proof.md) supplies the packing, meshing and gradient estimates, a simpler two-sided pressure bound, and local order theorems. A single rotated, translated lattice matches the particle positions on growing balls of radius $o(\sqrt{\log z})$ with vanishing total squared error in probability. A local bond observable is coherent up to $o(\log z)$.
3. [Finite brackets, rates and canonical entropy](rates.md) gives explicit finite-size errors for the auxiliary constant and quantitative remainders.
4. [Scope and sources](sources.md) distinguishes the thermodynamic claim, the numerical prediction and the required finite-activity DLR nonuniqueness. The last remains open here.

## Reproduction

Run the following in this directory. The first three commands require Python 3 with its standard library and assertions enabled. The last uses a Lean project with Mathlib as specified in [the report](lean-report.json).

~~~sh
python3 -IB check.py
python3 -IB tiles.py
python3 -IB replay.py
lake env lean Bounds.lean
~~~

Compare with [geometry output](checks.txt) and [tiling output](tiles.txt). The finite tests check the geometric and combinatorial steps on examples. [Lean](Bounds.lean) checks supporting real algebra. The official checker requires the full fixed transition theorem. We claim no official checker score.

[Work log](log.md) · [UTC technical record](actions.jsonl) · [replay](replay.py). The technical record is a selected, normalized set of research actions, including source checks, intermediate estimates, changes and verification results. File-edit entries replay in memory. Other entries describe the indicated inputs and outcomes. The replay checks consistency of recorded versions and hashes and does not re-prove the theorems.
