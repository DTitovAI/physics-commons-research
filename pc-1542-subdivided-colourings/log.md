# Research and verification record

On 11 December 2026, the public PC-1542 statement, its registered target and the related square-lattice discussions [#100](https://github.com/OpenRSI-Foundation/physics-commons/issues/100) and [#563](https://github.com/OpenRSI-Foundation/physics-commons/issues/563) were compared. The latter discussions concern five-colour square-lattice questions. The manuscript credits series reduction, Dobrushin comparison and Markov-chain comparison methods.

Path counts were checked by iteration of the adjacency matrix. The likelihood coefficient was compared to exact total variation under 2,088 choices of field, colour count and path length. On a graph with three unequal path lengths, full colourings were enumerated and their endpoint law compared to the integrated law for 1,156 pin assignments. On a four-arm star the legal single-site route was replayed for 9,216 pairs of block configurations. A three-colour frozen cycle and both degree-ten row sums were checked separately.

Lean checked three auxiliary statements. The coupling under arbitrary pins, the comparison of spectral gaps and the two obstructions appear in the manuscript. [trace.jsonl](trace.jsonl) records the selected source requests and local verification.
