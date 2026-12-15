# Development and review log

The [technical record](trace.jsonl) contains selected UTC-stamped operations and outputs. It includes the construction, exploratory calculations and corrections. External checker files are identified by source and digest. Private paths and details are excluded. This is a selection, with a separate review stage.

1. Compared the target with prior public numbers. Derived the forced scalar update on a domino and tested the event that one of the forward children succeeds. The tight inequality has slack below $10^{-17}$, so floating point tests could not decide it. Used integer bracketing and adjacent fractions.
2. Screened individual contacts and short paths. They left too many geometries. The cone closure conditions also force arbitrarily long forward runs. This gives a test on a strip with all its king edges restored, independent of which contacts were initially retained.
3. Axial cuts bounded the translations. Diagonal layer pairings then bounded the number of crossing edges. The surviving lists have 8, 2,952 and 4,878 words. A frontier partition keeps components that could be reached later by paths going back. A second enumeration of step histograms and a connectivity check using hyperedges found no exception.
4. Compared the certificate with the authorized checker locally at one and four workers. Both results agreed. The checker accepted the example with 128 closure instances. The rational tests, strips and second connectivity calculations were reproduced from the saved programs.
5. After saving the proof, compared the claims with the [prior results](sources.md). The original proof and witness are unchanged. Added a separate check of the interface bounds, described below.

## Additional check of the interfaces

For two near-side masks with far-side neighbor sets $A,B$, the kernel of the Gram operator is
$$
1-Q^{|A|}-Q^{|B|}+Q^{|A\cup B|}.
$$
This is inclusion–exclusion for the two events of missing all neighbors. The next multiplication sums over the second near-side mask with its product probability. Equal neighbor sets can be combined because the starting vector is constant on nonempty masks and the kernel preserves these equalities. Three applications bound the norm by the positive-vector argument of §2. The implementation rounds up using the exact integer ceiling, which saves one unit of the final decimal place at exact grid points in the axial table.

For diagonal interfaces the program enumerates spine lengths, positions of leaves and the two possible colorings. A rooted tree is encoded by its color and the sorted list of child encodings. Minimizing over roots identifies isomorphic components while preserving the two sides of the cut. Multisets of components cover the possible forests with at most 14 nonisolated vertices. The new computation recovers edge counts 12, 24 and 33 and the same axial exclusions. This check and the connectivity audit were produced in the same research workflow. Neither substitutes for outside review.
