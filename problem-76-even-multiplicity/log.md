# Development record for Problem 76

Denis Titov · Independent researcher

Work on 2026-12-15, UTC. [Technical selection](trace.jsonl) and [program output](checks.txt).

## Discovery

The two parity cases were studied together. A singleton conditioning guess failed. On a five-cycle with a new point F, toggles A, B, F conditioned on D fail on the star with weights (1,1,1,3,1,1,0). A longer consecutive conditioner and its two neighbors worked. In the early rank search a submask update kept only one monomial and an impossible rank exposed it. Restoring both halves and testing cuts independently resolved the issue.

The initial successful term was conditioned on a block of length k between the two boundary sites, adjoining one extra site. Satisfiable cube constraints gave individual maps for all five cases. Reordering the windows revealed the alternating paths. We retained just the parities at the two ends, a separate empty state, and the four remaining bits. A general SAT solver found the 80-entry table. The submitted maps were reconstructed from this table instead of using the original five individual maps.

For multiple paths we regenerated the seven-party seeds using search/more.py. Splitting one terminal and adding a further alternating term on the two regions outside an intersection produced 18 eight-party candidates after necessary tests and signature filtering. We used the first one, never assuming this search exhaustive.

Earlier accepted work includes [898](https://github.com/OpenRSI-Foundation/physics-commons/issues/898) and [1030](https://github.com/OpenRSI-Foundation/physics-commons/issues/1030). The first family here might agree with earlier work up to relabeling. We seek review of a quantitative multiplicity theorem beyond the existence question.

## Final extension and attempts to falsify it

The proof for one path preceded the administrative screen. For the final extension we combined the existing paths, first two and then three, with disjoint sets of copied terminals. Each extra D row prescribes the state with both endpoint bits set. The signature count uses the smaller shore, keeping all repetitions. It is insensitive to changing the purifier. We compared the closed count against actual masks through T=11, expanded all maps through T=2 and tested the zero-parameter and boundary branches separately. One intentionally damaged finite table failed its edge test.

All five official cases reached L4 locally before and after reconstructing the maps. A final run with the report in place also returned 100. The shipped numerical files were reproduced byte for byte. The direct audit uses packed cut values, including an unpacked scalar comparison on small rows. The program does not score the general theorem. See [README](README.md) and [the report](submission/report.md) for exact commands and references.

The review of current project metadata, titles and acceptance notices took place after the initial proofs were saved. This screen was for priority and selection of the claim. It did not supply any proof, facet, test configuration, target coefficient or method. The multiple-path argument extends our own one-path construction. We did not consult linked third-party datasets or solver code. We ask reviewers to compare against recent submissions directly.

The selected technical record includes retrieval metadata, exploratory summaries, timestamped retained search programs and outputs, proof drafts and edits, and repeated checks. Artifact times denote file modification, and summary times denote recording. A path in test diagnostics was removed. The record is a selection, not a complete session export. Earlier intermediate outputs and drafts are superseded by the final files.
