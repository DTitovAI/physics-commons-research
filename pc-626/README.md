# PC-626 · Renormalization on complete spin laws

**Proposed full solution to the formulation on measures.** The [question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-626) asks for a rigorous block map that works through criticality and supports a study of fixed points and stability. In three dimensions it does not require convergence to a non-Gaussian law.

The square of a block average, in expectation, sets the size of the worst linear response to perturbations of the input law. To see it, encode every finite linear probe by its characteristic function with a second-moment weight. The exact update replicates coefficients and divides by a single scalar. This controls all finite marginals in one space. Gaussian additions with finite correlation range witness the lower bound. On the actual cubic Ising temperature curve a separate test at a single block size detects the failure of equicontinuity at the transition.

* [Proof](proof.md) gives the transformation, two norm choices, the matching derivative estimates, fixed-law spectral radius and the temperature test.
* [Internal review](review.md) checks scope, the possibility of vanishing denominators, the order of limits and realizability.
* [Technical log](log.md) and [selected technical events](trace.jsonl) document the derivation and tests. The selection omits some commands, searches, attempts and intermediate outputs. Personal data and local environment identifiers have been removed.
* [Checksums](SHA256SUMS) and [expected outputs](checks.txt) accompany two small tests. Run `python3 -I -B check.py` and `python3 -I -B crosscheck.py` with Python 3.10 or newer and assertions enabled. Both use the standard library.

The underlying block-sum rule has a long history. The adaptive normalization and compact domain follow [Qian, #3106](https://github.com/OpenRSI-Foundation/physics-commons/issues/3106). Our claimed advance and comparison with the probabilistic renormalization literature are in Section 7. The worst gain on laws is not a measurement of the thermal critical exponent.

Denis Titov · Independent researcher. OpenAI Codex assisted with research, derivation, writing and checks. Review of the mathematics and scope is requested. Text and data under CC BY 4.0. Code under Apache-2.0.
