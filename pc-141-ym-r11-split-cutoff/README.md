# YM-R11 · How far a hard spin cutoff can be pushed

This is a partial contribution to [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/), block [YM-R11](https://openrsi.foundation/openrsi-physics/yang-mills/YM-R11/). The model is the four-dimensional discrete Wilson SU(2) transfer at fixed $b=10$. All periods are at least four. Spin is half the nonnegative integer representation label.

The [proof](proof.md) determines the constant offset in the hard-cutoff law for the Gram vacuum and largest eigenvalue. It gives explicit two-sided bounds on the loss, including at finite time, and a separate absolute comparison of ordered fifth powers across a cutoff in all orientations. An affirmative gap test still requires physical input. In particular the loss of the top eigenvalue need not equal the error in the ratio of the first two levels.

## Reproduction

Run the following in this directory using Python 3.9 or later, with the standard library alone.

```
python3 -I -B check_geometry.py
python3 -I -B check_projector.py
python3 -I -B check_threshold.py
```

See the [recorded outputs](check_output.txt), [internal checks and limits](audit.md), [work note](log.md), [three timed reruns](trace.jsonl) and [checksums](SHA256SUMS). The controls test local incidence, the first nontrivial balanced projector, character estimates and the offset arithmetic. Last floating-point digits may vary. No large Wilson transfer is diagonalized by these scripts. The proof requires mathematical review.

## Antecedents and scope

- [Denis Titov, #4310](https://github.com/OpenRSI-Foundation/physics-commons/issues/4310), [fixed version](https://github.com/DTitovAI/physics-commons-research/blob/9b6833b6157cc574dbaa336f55b83e4fbd0a0000/pc-141-ym-r11/proof.md). The previous relative truncation and sufficient two-cube criterion motivate the finite computation in §5.2. The present proof does not establish that the numerical criterion is met.
- [Jinchen He, #5945](https://github.com/OpenRSI-Foundation/physics-commons/issues/5945), [spectral proof](https://github.com/Greyyy-HJC/PC-141-R11/blob/82c5114c145f156ba72a2053c09a066224be8a27/proof.md) and [finite test](https://github.com/Greyyy-HJC/PC-141-R11/blob/82c5114c145f156ba72a2053c09a066224be8a27/local.md). The two-layer estimates, leading sixth-power law, associated $1/6$ scale, positive interpolation and rotated transfer for a single route precede this note. The constant left open in §4 is addressed here by the optimized two-layer weights and a projected insertion on four routes. The separate finite test in that work has its own error budget.
- [Mihajlovic, arXiv:2611.11534, Theorem PT.1](https://arxiv.org/pdf/2611.11534), also identified in the spectral proof above. A reflection-positivity argument after removing crossing plaquettes bounds a neighboring-layer covariance. The projected four-route construction here treats an arbitrary high link label and the extensive cost of truncation.
- [Huai-Ming Yu, #4770](https://github.com/OpenRSI-Foundation/physics-commons/issues/4770), [rectangular comparison](https://github.com/hmyuuu/OP/blob/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/PC-141-YM-E1/proof.md), gives related sufficient conditions from purity. They are not assumed in the cutoff calculation.
- The finite clusters in [#4407](https://github.com/OpenRSI-Foundation/physics-commons/issues/4407) and [#4427](https://github.com/OpenRSI-Foundation/physics-commons/issues/4427) concern a different comparison. The four spatial plaquettes in §4 are an insertion in the full periodic measure. No finite isolated subsystem replaces that measure.

The immutable versions above specify the comparison. The result is offered for review without claiming priority beyond the stated comparison.
