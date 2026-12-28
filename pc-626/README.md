# PC-626 · Renormalization on complete spin laws

Partial result on law-space amplification and temperature dependence for the normalized block sums already used by [Qingyun Qian in #3106](https://github.com/OpenRSI-Foundation/physics-commons/issues/3106). Stability in these spaces does not distinguish the critical model from the high-temperature iid Gaussian limit. No fixed law is identified as the scaling limit of the critical cubic model. The full eigenvalue disk in §5 is a property of the coordinates, without a spectral gap between shrinking and growing directions for $W_b<1$.

The square of a block average, in expectation, sets the size of the worst linear response to perturbations of the input law. To see it, encode every finite linear probe by its characteristic function with a second-moment weight. The exact update replicates coefficients and divides by a single scalar. This controls all finite marginals in one space. Gaussian additions with finite correlation range witness the lower bound. On the actual cubic Ising temperature curve a separate test at a single block size detects the failure of equicontinuity at the transition.

* [Proof](proof.md) gives the transformation, two norm choices, the matching derivative estimates, fixed-law spectral radius and the temperature test.
* [Internal review](review.md) checks scope, the possibility of vanishing denominators, the order of limits and realizability.
* [Technical log](log.md) and [selected technical events](trace.jsonl) document the derivation and tests. The selection omits some commands, searches, attempts and intermediate outputs. Personal data and local environment identifiers have been removed.
* [Checksums](SHA256SUMS) and [expected outputs](checks.txt) accompany two small tests. Run `python3 -I -B check.py` and `python3 -I -B crosscheck.py` with Python 3.10 or newer and assertions enabled. Both use the standard library.

The underlying block-sum rule has a long history. The adaptive normalization and compact domain follow [Qian, #3106](https://github.com/OpenRSI-Foundation/physics-commons/issues/3106). Our claimed advance and comparison with the probabilistic renormalization literature are in Section 7. The worst gain on laws is not a measurement of the thermal critical exponent.

Denis Titov · Independent researcher. OpenAI Codex assisted with research, derivation, writing and checks. Review of the mathematics and scope is requested. Text and data under CC BY 4.0. Code under Apache-2.0.
