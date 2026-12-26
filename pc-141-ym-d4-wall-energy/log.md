# Research log · 26 December 2026 UTC

**20:34–20:39.** Read the [public roadmap](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D4/), the problem register and the source definitions in YM3 I. Compared the first-passage data, the scalar normalization and the use of flat tests. Inspected the related D4 and D5 contributions. The pinned YM3 I and II sources and the current main copies had identical respective hashes at retrieval. Searched for multilevel averaging, free energy, plaquette fluctuations and weak-coupling central limit results. The sources used for comparison are in [review.md](review.md).

**20:40–20:43.** Calculated the free and fixed-wall curl dimensions. Fixed the boundary gauge before the interior forest. Used a boundary action threshold and an affine Gaussian minimum instead of a zero-mean approximation at a fixed boundary. Compared nested conditional variances. The half-face assignment allows each cube to be reflected into a neighbour. The first variance-only draft used Fourier lag positivity for smeared probes and a preferred subsequence of periodic tori.

**20:44–20:47.** Replaced the variance argument with a positive exponential estimate, the packing method of YM3 I and summable moving-window pressure bounds. This allows arbitrary periodic Gibbs states for almost every fixed label and gives higher moments. The direct Jensen estimate lost a factor growing with the grid size. Conditional lower bounds on regular cells cancel this loss. Extended the separated statement to flat Schwartz probes and constructed an explicit finite loop approximation on each shrinking cell boundary.

**20:47–20:50.** Ran the finite checks using the command below. The first version had a false expected coefficient beyond the truncated Fourier sum. Corrected it by collecting the last two entries and wrote the endpoint formula explicitly in the proof. Rerunning gave the counts in [checks.txt](checks.txt), including 7,368 nonconstant words. The independent curl counts agree on sides 1 through 8. The [audit](review.md) examines the difference between a contact law and a nonzero separated limit. A new comparison of open and closed issue texts and the public catalog found no change among the related texts screened. No claim of exhaustive literature coverage.

~~~sh
python3 -I -B check.py
~~~

[Selected events in UTC](trace.jsonl) include search queries from the session export and locally recorded steps, earlier technical drafts, finite-check commands, outputs and fixes. Some commands, searches, intermediate outputs and edits are omitted. Personal data and local identifiers are excluded. Superseded drafts are for provenance only. Use [proof.md](proof.md) for the argument. No project checker is listed for PC-141.
