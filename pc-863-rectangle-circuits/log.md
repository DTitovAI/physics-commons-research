# Technical summary

The search started with the previously counted four-ternary versus three-binary setting problem. Yang and Qian, Section 3.5, cover that count. It is excluded from this claim.

For two fixed measurements the difference of the two binary answers is a potential difference on a complete bipartite graph. Passing to ordered potential levels turns every binary row into nested cuts. The earlier tie-support analysis for two ternary measurements led to the test of refinements after removing missing cells. Integer elimination enumerates minimal dependencies of projected cuts, followed by role assignments and grouping. A direct tight-row calculation checks the resulting representatives.

The first exploratory implementation of support extension omitted the next level after singletons. The corrected loop carries the representatives forward. The final version also checks the number of labelled subsets reached at every level and compares the two symmetry counts. The formal target in the official package has different setting and outcome counts from the new family.

[Selected events](trace.jsonl) include search terms, retrieval records, calculation notes, proof and test snapshots, commands and outputs in UTC. Some searches, drafts, commands and exploratory runs are omitted. Personal and local environment identifiers are excluded from the technical selection.
