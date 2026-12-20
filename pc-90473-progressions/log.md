# Work log, 20 December 2026 UTC

- Read the problem proposal, the two primary papers in [review.md](review.md), and the catalog entry. The proposal sets the local Jacobian condition rather than a reconstruction algorithm.
- Tried two routes. A complex Fourier witness works at the prime endpoint. Picking fixed sparse anchors and requesting isolated differences as in the prior sparse argument would be expensive at positive density.
- Switched to consecutive anchors. The two interval orientations initially caused ties in the exponent calculation. A quarter-unit offset separates both orientations. A cyclic shift of all assigned rows remained possible. Minimizing over all injections and using an unused row removes the tie.
- A single direction suggested a density below the root of $(1-p)^2=p$. Counting progressions in all long directions gives the fourth power. Checked the second moment for coincident patterns, guards at the reserved interval, self-inverse fibers, and the fixed-size conditioning.
- Ran **python3 -B check.py**. An initial code comment misidentified the order-15 example as non-split. I corrected that comment and added an order-16 subgroup of a factor of order 32. The finite results are in [checks.txt](checks.txt). The paper leaves the general endpoint unresolved.

[Selected technical record](trace.jsonl) includes source receipts, intermediate notes and technical files. Some exploration, searches, commands, edits and outputs are omitted. Timestamps are for the recording of each entry.
