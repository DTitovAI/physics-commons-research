# Research and verification log

4 December 2026, UTC. Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with the work.

* Located PC-861 in both project catalogues. It requests conditions on the state pair for exact single-copy deterministic LOCC and lists expert review. The public GitHub issue search for the problem identifier found zero earlier issues before filing. [Project index](https://github.com/OpenRSI-Foundation/physics-commons/blob/f99a1ce5eac5d472754afd610963bf0944662fc8/problems/index.json#L13129)
* Read the strictly incoherent freezing theorem of Bai and Du and the one-way simulation of Chitambar and Gour. The former already gives permutation and phase alignment under a strictly incoherent map. The open point for this argument was the possibility of collisions under general product Kraus operators. [Bai and Du](https://arxiv.org/abs/2301.05891) · [Chitambar and Gour](https://arxiv.org/abs/1602.06969)
* Used trace preservation on a pair sharing a neighbor to exclude a collision. Checked the graph condition against an explicit two-way local measurement on a cycle. The six-level calculation builds the full bipartite Kraus operators, applies them separately for each outcome, and independently diagonalizes both partial transposes.
* Checked the 2026 reversible two-qutrit classification when examining the conjugate-state example. Kept the finite-copy obstruction with restricted catalysts and reported the scope of the earlier one-copy result. Used exact diagonal-weighted moments for the tensor calculation. [Song, Zong and Yang](https://arxiv.org/abs/2610.05234)
* Ran the exact verification with SymPy 1.14.0. All 28 normalized cycle outputs agree with their targets. The feasible star example loses purity by $29/10368$ at unchanged negativity. For the conjugate qutrit pair, the exact linear system is infeasible and a separate population functional separates every phase-admissible permutation by at least $1/36$. [Checks](checks.json)

The public record of the verification commands and outputs is linked below. No official checker is registered for PC-861. [Redacted tool record](trajectory.md)
