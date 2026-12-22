# PC-90200 · Uniqueness below five for PEPS cores joined by a class of entangled links

**Partial result.** [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90200) · [Proof and example](proof.md) · [Scalar certificate](scalar.txt) · [Matrix tests](checks.txt)

Suppose each Gram is the image of a core of condition number below five under a tensor product of unital completely positive maps whose trace adjoints send the identity to positive definite matrices. Uniqueness holds if each induced link is a sum of locally filtered positive operators whose partial transposes are nonnegative on all vectors of Schmidt rank at most two, or locally filtered $I+P$ with $P\succeq0$ of product expectation at most two, allowing both types in a sum. This includes links $I+b|\Omega\rangle\langle\Omega|$ for unnormalized $\Omega=\sum_i|ii\rangle$ and $0\le b\le2$, with a sharp all-filter estimate at two.

Section 5 gives a four-regular example above 4.7 with negative partial transpose and only scalar compatible symmetries. The unrestricted interval above 4.09670 remains open. The result does not imply convergence from every initialization.

## Method

The derivative alternates ordinary and harmonic variance costs, dual under the geometric-mean pairing. A filtered two-leg inequality closes the estimate at the links, and continuation gives uniqueness.

## Comparison and attribution

[Zhang and Cui, #2079](https://github.com/OpenRSI-Foundation/physics-commons/issues/2079) supply the scalar covariance bound, polar transport, continuation argument and constant-string example. [Qian, #2273](https://github.com/OpenRSI-Foundation/physics-commons/issues/2273) gives partial-trace and symmetry tests. [Zhang and Cui, #2378](https://github.com/OpenRSI-Foundation/physics-commons/issues/2378) reach 4.09670 for unrestricted matrices.

[Scope and review notes](review.md) · [Zhang and Cui, pinned derivations](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/fb9c596438b2482c06d8aa18a34399dcbb4e3066/gram) · [Midha et al.](https://arxiv.org/abs/2604.21919) · [George and Tomamichel](https://arxiv.org/abs/2505.15281)

## Reproduction

Run from this folder.

~~~sh
python3 -B scalar.py
python3 -B check.py
~~~

Use assertions. [scalar.txt](scalar.txt) records a separate exact implementation of the scalar certificate of Zhang and Cui. [checks.txt](checks.txt) records filtered link, derivative and example tests. The matrix argument is analytic.

[Technical log](log.md) · [Selected technical records](trace.jsonl) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
