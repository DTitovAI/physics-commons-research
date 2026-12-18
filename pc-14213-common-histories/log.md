# PC-14213 · Work log

18 December 2026, UTC. File snapshots and selected technical actions are in trace.jsonl.

* The public problem asks for a common decoherent family and an account of imperfect local records. No official checker is listed. A comparison of the problem number with submissions and listed results gave no direct match.
* Read Riedel, Zurek and Zwolak on the difference between recorded branch vectors and their historical projectors. Compared this with the fixed-state record problem and single-family bounds in the more recent references. Check separately what is true of the records, what is true of the past projectors, and what is true of their chronological products.
* Test cases to include: complete records on arbitrarily many disjoint fragments, equal-time compatibility and interference after insertion of the other family's projectors. Control of small errors should specify its dependence on the number of alternatives.
* A uniform register followed by a flagged rank-one test gives a gap p(1-1/m) despite arbitrarily many perfect copies. Moved every step into the final frame and compared the growing chronological array with a fixed product of prefix records. A different protected copy can be chosen at each step, with a change cost in each direction.
* Tested small errors by rotating the two group-average vectors of m labels. At m=256 the individual error was about 0.00209 for a shift above 0.43. For binary labels the reflection of the selected later event yields the exact square-root bound, attained by a parity projection and an X readout.
* Ran python3 -B check.py. An initial interpreter lacked NumPy. The verified run used NumPy 2.3.5. Checks include exact arithmetic for six binary cases, 100 mixed-state numerical tests, and three four-step examples using different protected copies.
* Grouping the readout sectors by selected labels led to a positive matrix program. Permuting the early labels before reconstructing columns enforces orthogonality. Its three-scalar dual reduces to blocks of order at most three. An exploration of the unrestricted-record dual suggested a four-label certificate. The full calculation checks the lift and 512 principal minors exactly. Numerical comparisons of the compressed and full dual spectra run through m=15.
* Ran lake env lean Bounds.lean on scalar inequalities. Removed an unused premise and verified the revised file. The internal adversarial review is in review.md.

The accompanying UTC selection contains technical file writes, selected searches with matched inspected source links, article metadata, research milestones, test commands and results. Earlier snapshots are superseded by the standalone files. Diagnostic paths, where present, are marked as removed.
