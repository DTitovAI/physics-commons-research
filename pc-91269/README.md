# PC-91269 · The ball minimizes the first clamped-plate eigenvalue at every positive tension in dimensions two and higher

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

For each $n\ge2$ and $\tau>0$, the first clamped-plate eigenvalue is minimized by the ball at fixed positive finite volume, allowing arbitrary changes of sign in the trial functions. The argument adapts the two tangent comparisons of Dai, Sun and Zhang with the shift of Zhang and Cui. It establishes the factor one including the range in dimensions four and higher left open by the asymmetric flux comparison.

## Reproduction

With Python 3, run `python3 algebra.py` with SymPy 1.13.3 and `python3 check.py` with NumPy 2.5.5 and SciPy 1.18.1. Compare with [symbolic output](algebra.txt) and [radial diagnostics](check.txt), allowing last-digit differences in floating point. [The symbolic check](algebra.py) uses the differential system in the proof to recompute the two derivative expressions including each separate branch. The two polynomials are checked coefficient by coefficient.

## Scope and provenance

The claim is the sharp inequality in the question. Uniqueness of the domain and the separate zero-tension problem are outside the claim. The key checks for review are the profile dichotomy in §2, both derivative signs for the maximum in §3.1, the forward switch in §3.2 and the passage through zeros and plateaus in §5. The proof is analytic. The scripts only check identities and sample profiles.

[Xinglang Zhang and Zhiqing Cui, problem proposal #11396](https://github.com/OpenRSI-Foundation/physics-commons/issues/11396) · [Freitas and Leylekian, Extremal problems for clamped plates under tension](https://arxiv.org/abs/2507.07040) · [Dai, Sun and Zhang](https://arxiv.org/abs/2612.19965) · [Zhang and Cui](https://github.com/DelicateNorman/clamped-plate-positive-tension/blob/41ec45c19f5e9983eac1a890318266411c4a2550/proof.md) · [Haoyu Sun](https://github.com/DavetheSlayer/physics-commons-solutions/blob/ab942f6b7150afa115f5581c97b76765929e9bf2/pc-91269/proof.md) · [Yue Ma](https://github.com/yuema137/physics-commons-tasks/blob/8ab222628232f18b1eb8bec6aa09d5007af02265/results/pc-091269-plate-flux/plate-flux.md)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
