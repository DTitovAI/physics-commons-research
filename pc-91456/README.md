# PC-91456 · A finite strictly positive persistence prefactor for the equilibrium exclusion current

Denis Titov (DTitovAI) · proposed full solution, for expert review.

[PC-91456 · Is there a finite persistence prefactor for the equilibrium current in a single file?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91456) · [Proposal #14240](https://github.com/OpenRSI-Foundation/physics-commons/issues/14240) · [Zhang and Cui, pinned analysis](https://github.com/DelicateNorman/single-file-current-persistence/blob/7af4aa673fd743632f66de87ea0a6857c09b12bb/proof.pdf)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

For Bernoulli half-density on the infinite line with rate-$1/2$ interchange clocks, $T^{3/4}\mathbb P(\sup_{0\le t\le T} J_t=0)$ converges to a finite strictly positive constant. The proof transfers ratios against a common Gaussian wall probability and uses the record identity for the initial pair 10 to determine the normalization.

## Relation to prior work

Xinglang Zhang and Zhiqing Cui obtain a record identity, a conditional equivalent for the initial pair 10, and bounds on the equilibrium probability with a subpower loss in the upper bound. I use their record identity and martingale representation to identify the limit for the full mixture by a local coupling and comparison of two survival probabilities.

Please check especially the within-slab and across-slab estimates in §§2–3, the resampling and localization in §4, and the order of the two cutoffs in §5. The argument includes every jump. It gives existence and a ratio characterization, without a numerical evaluation of the prefactor.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3 standard library. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

The diagnostics check 120 exact record increments in finite reflecting systems, three sample precision matrices, 1,936 covariance identities and the error exponents. The proof for infinite volume is analytic. The catalogue lists expert review and provides no automatic checker.
