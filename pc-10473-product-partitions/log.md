# Work log, 24 December 2026 UTC

The local partition proposal is Conjecture 2 of McNulty, Pammer and Weigert and Conjecture 6.1 of McNulty and Weigert. The catalogue also records the positive case with a qubit subsystem. Both number searches for PC-10473 returned no matching issue.

Start from contexts of four orthogonal rays on one side, with one coordinate per context on the other. For a ray repeated twice, mix its two coordinates by real sum and difference. The resulting product vectors remain a complete orthonormal basis. On the coordinate side each mutually orthogonal family needs disjoint coordinate pairs. The 18-ray configuration of Cabello, Estebaranz and García-Alcaine gives nine coordinates, leaving at least one uncovered. In the explicit parametrization change the sign of the second coordinate of their four-dimensional vectors and reorder contexts and rays.

The idea generalizes to contexts with other multiplicities. For each ray mix the coordinates of all its occurrences with no zero entries. If contexts intersect in at most one ray, two distinct overlapping supports cannot cancel. A full partition would colour the original rays so that all colours occur exactly once in each context. Conversely a colouring gives such a partition. Test this with the 13-ray qutrit configuration of Yu and Oh completed by auxiliary rays. This tests three-colourability, which differs from a single zero-one valuation.

To make both partitions fail in one basis, use one copy of the obstruction in each orientation on separate orthogonal rectangles. A coordinate completion on the remaining large rectangle could supply a missing ninth vector. Instead use a rational reflection basis with unequal absolute entries in every column, so no such vector can be imported.

Running python3 -I -B check.py in this folder verifies the 36, 48 and 169 product states by integer dot products before normalization. The maximum in the 36-state example is eight, rising to nine in the unmixed control. All eight colour choices after fixing the three axes are excluded.

The public catalogue, contribution index and open and closed issue searches under both number formats were checked again. Searches included the authors, the two conjecture numbers, product bases, partitions and Kochen-Specker constructions. No earlier submission for this card was located. Priority has not been established by these searches.
