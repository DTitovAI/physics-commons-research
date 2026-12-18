# Work record for PC-3540

18 December 2026, UTC. OpenAI Codex assisted with the literature search, construction, drafting and tests. The selected [technical record](trace.jsonl) contains timestamped source metadata, checkpoints, file versions and test outputs. Intermediate versions are superseded by the final files. This is a technical selection.

* Compared the covariance definition of Newman, Read and Stein with Read's indecomposability assumption. The [catalogue question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3540) asks about translation-ergodic disorder without assuming independence.
* Revisited the symmetry issue from [PC-4162](https://github.com/OpenRSI-Foundation/physics-commons/issues/355). The fully mixed model in [PC-3543](https://github.com/OpenRSI-Foundation/physics-commons/issues/2217) has a different disorder hypothesis. No result on self-overlap in that model is used here.
* Tested direct and detour paths on one column and then the product lift of the decoupled plane specification. Added a random frustration sign, distinct active strengths and the spin-gauged variant.
* Audited the effect of the lateral cut, finite perturbations and the difference between tilting a mixture and mixing normalized tilts. Added the comparison through a one-step larger box and the proof of independence of the finite repair.
* Checked the rational identities in Lean. Enumerated all internal signs with and without the prescribed relation in Python. The final test also certifies that its chosen terminal strength lies in the sampling interval. Compared against Nishimori's correlated-disorder mapping.
* The catalogue and public submission comparison returned no prior solution for this problem number at the recorded check. [Review notes and sources](review.md) give the precise scope. The result is a written proof candidate pending independent evaluation.
