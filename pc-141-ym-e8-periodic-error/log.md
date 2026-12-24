# Technical milestones for YM-E8

2026-12-24 UTC. Times below are recorded retrieval or local file checkpoints, rounded down to seconds. They do not date the discovery of individual mathematical statements. This is a selected technical record with a summary of unsuccessful controls. The [machine-readable checks](trace.jsonl) are reruns. The original session export, complete search history, intermediate commands and draft revisions are absent. This record alone does not meet a full trajectory requirement.

* 10:35:52–10:36:00. Compared the open block and adjacent results with the project catalog and issue titles and bodies, including searches for PC-141, YM-E8 and Yang-Mills. Used #4762 section 9 as the unsigned baseline. Recorded the target and three tests.
* 10:36:46–10:36:49. Retrieved the linked November statements, assessment material, Fedotkin manuscript and target pages. The Springer PDF in the roadmap did not yield a usable document. Used the finite construction linked from #6341 and checked the cut and normalization separately.
* 10:38:39. Recorded levels.py and its output. The two-level inequality held in 648 tests. The spectator reading tends to 1/12 while the ground reading stays 1/8.
* 10:41:56–10:43:32. Recorded the transfer model, moment and insertion normalization, compression estimate, first-atom analysis and degree bound. The collision test requires counting one eigenvector separately from the full mass of the limiting atom.
* 10:44:20. Recorded rational and floating controls. Tested a signal agreeing exactly while its square has error -21. The collision cases had 2, 3, 5 and 11 levels.
* 10:45:22–10:45:32. Added the two-ratio isolation criterion and verified the longer-period error bound with rational data. The first successful indices in the five examples were 6, 1, 1, 6 and 2.
* 10:46:02–10:46:37. Recorded the theorem index and annotated source comparison. Compared with standard Gaussian quadrature, lattice Lanczos methods, power distillation and permutation filtering.
* 10:46:43–10:46:52. Rechecked the target, pinned materials, project rules, open and closed submission texts. The additional PC-141 entry concerned YM-D8. The E8 question was unchanged.
* 10:47:03. Recorded the [internal audit](audit.md), including precision and coverage limitations.

Reproduction commands below are given relative to the materials directory. The checks use no downloaded observations.

    python3 -I -B levels.py
    python3 -I -B filter.py
    python3 -I -B limits.py
