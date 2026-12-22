# PC-90610 · No zero-energy flat-band return at the first chiral magic angle for any nonzero real tunnelling strength

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090610/) · [Proof](proof.md) · [Internal review](review.md)

The all-coupling question at the first simple chiral magic parameter and its negative. I give an obstruction at other parameters but do not establish the assertion for every simple real magic parameter.

For the specified three harmonics, if $.583\le|\alpha|\le .589$ and $\lambda$ is real and nonzero, some physical momentum has invertible $H_k(\alpha,\lambda)$. In particular $\mathcal F(\alpha_\star)=\{0\}$ at the first positive chiral magic parameter and its negative. At other parameters with invertible deleted block and a nontrivial fourth-order obstruction the necessary equation leaves at most one positive value of $(\lambda/K)^2$.

Complexify the two momenta independently, separate the two Fourier centers and remove the first scalar term by a gauge. A fourth-order Schur calculation gives a necessary affine equation in the squared coupling. Certified polynomial residuals and an inverse bound in the infinite Fourier space force both real coefficients to be negative on the positive first-angle interval.

[Problem proposed by Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4683). The proposal supplies the question. No earlier solution submission to this problem was used.

[Huang and Stubbs, Theorem 2.4 and Propositions 2.3 and 2.5](https://arxiv.org/abs/2608.31147v1) · [Becker, Humbert and Zworski, Theorem 3](https://arxiv.org/abs/2208.01620)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The integer certificate checks the deleted inverse, residuals and coefficient signs. A higher-degree rerun retained the signs. Direct finite sections were used only as diagnostics.

The certificate is part of the proof. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
