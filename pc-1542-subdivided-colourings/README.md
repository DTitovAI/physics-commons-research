# When three colours screen a boundary and four suffice for recolouring

The [manuscript](proof.md) studies proper colourings of graphs formed by replacing each edge of a bounded-degree graph by a path. It proves spatial mixing under arbitrary admissible fixed colours, compares the single-vertex sampler to a block sampler and gives examples proving sharpness on sufficiently long subdivisions. This resolves a subclass of [PC-1542](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1542).

Run `python -B verify.py` with Python 3. The script uses the standard library. It compares the path formula with exact counts, evaluates pinned distributions, enumerates recolouring routes and checks a frozen cycle. The expected results are in [verification.json](verification.json).

In a Lean 4.35.0 Mathlib environment, run `lake env lean /path/to/PathCounts.lean`. The [source](PathCounts.lean) and [Lean record](lean-check.json) cover the path recurrence, the likelihood bound and the degree-ten constants. The comparison for arbitrary graph size is proved in the manuscript.
