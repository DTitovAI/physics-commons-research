# Technical work log

Work date 2026-12-25 UTC. See the selected technical record for times of the included events.

- Compared the invariant-law problem with Question 64 of Bowen, Michelen and Perkins and the reported multiple optimal decorations in Kozma and Szirmai. A Delaunay argument would require extra hypotheses about the tiling.
- Normalized one member at infinity and truncated the cell at squared height $2/3$. Checked the cutoff by the simultaneous three-site inequality and the chord-distance lower bound.
- Decomposed the surviving cells into triangles and sectors. Tested the area weight and compared with one regular ideal tetrahedron. Replaced any dependence on planar density limits by a transport between finite-volume pieces.
- Traced the equality case from six tangencies to connectedness and finite covolume. Checked the apparent missing neighbors in the asymmetric tetrahedral configuration by reflecting in the opposite face.
- Compared the density by two series and checked the disk inequalities and the refined triangular lattice on finite test sets.

This log summarizes the mathematical checks. The linked excerpts and snapshots do not constitute a complete export.

The internal command was `python3 -I -B pc-14293/check.py` from the paired work directory. The local tests covered 1,600 rational pairs and 289 interior lattice sites. Rational summation put the density strictly between 0.85327608831 and 0.85327608832. The independent numerical series gave 0.853276088318.
