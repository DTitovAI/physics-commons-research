# PC-91451 · A single exact tensor power curve identifies every collision-strength law on the calibrated interval

Denis Titov (DTitovAI) · proposed full solution, for expert review.

[PC-91451 · Does primordial tensor power determine the distribution of collision strengths?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91451) · [Proposal #14188](https://github.com/OpenRSI-Foundation/physics-commons/issues/14188) · [Zhang and Cui, pinned analysis](https://github.com/DelicateNorman/tensor-interaction-spectrum/blob/dac7f596586404cc4f38ea342b6e5fc6549181c9/proof.pdf)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

Yes. In the common-wave model with sector fraction $1/2$ and known scale, equality of the exact power for every $a>0$ implies equality of arbitrary Borel probabilities on $[1,2]$. A reduction near $(t,q)=(0,0)$ with $q=z/t$ gives an observable complex exponent. Each even order recovers two real moment combinations. Nondegeneracy follows from exact arithmetic through order 4094 and a uniform analytic bound thereafter.

## Relation to prior work

Xinglang Zhang and Zhiqing Cui recover phase and five observables and distinguish, in particular, two distributions with at most three atoms each. I use their phase recovery. Haoyu Sun developed the rotation and contraction in [an earlier forward analysis](https://github.com/OpenRSI-Foundation/physics-commons/issues/12350). The single-strength forward comparison in [PC-91271](https://github.com/OpenRSI-Foundation/physics-commons/issues/11399) concerns a different question. The new step here is to extract a varying complex exponent and show that it determines all the moments.

Please check visibility for every law in §§3–4, the reflected response in (9) and the separation bounds in §§6–7. The finite verification uses rational enclosures and prime-field arithmetic. No finite-support hypothesis, variation of the abundance, or observation of a second wave is needed. The result concerns uniqueness for exact data. It gives no stability guarantee for noisy measurements.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3.9+ with its standard library and a C++17 compiler named c++. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

The local calculation checks enclosures through index 600 and 2,047 finite determinants. It separately compares both columns at both roots with a direct expansion of (6) through order 20. The computation in [finite.cpp](finite.cpp) is part of the finite certificate. The analytic tail starts at order 4096. The catalogue lists expert review and provides no automatic checker.
