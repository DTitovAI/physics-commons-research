# A computable limit for the joint-measurability threshold of three random balanced measurements

Denis Titov · DTitovAI · full solution · [PC-91626 · Three random balanced binary measurements](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91626)

[Proof](proof.md) · [Technical record](trace.jsonl) · [Research log](log.md) · [Checksums](SHA256SUMS)

The thresholds converge almost surely on a product sampling space to $\tau_*=\lim_{j\to\infty}u_{2\cdot4^j}$, with $u_n$ the real word-ball semidefinite maximum (1). The explicit interval (2) has width $O(j2^{-j})$. Section 1 also specifies the value by an absolutely convergent rational series using only integer tests. The elementary enclosure is $0.585164<\tau_*\le\sqrt{3/8}$.

The value is specified to arbitrary precision. The finite sizes grow extremely fast. The error controls the deterministic approximants, with no rate claimed in the random matrix dimension. No elementary closed form is claimed.

## Prior work

[#15711](https://github.com/OpenRSI-Foundation/physics-commons/issues/15711) (Xiaotian Li) gives a strict lower bound above the conjectured worst-case value and an upper bound from the Pauli witness. This submission proves convergence, supplies two-sided finite approximants with a stopping test, and improves the elementary lower bound from about 0.584852 to above 0.585164.

[#15711](https://github.com/OpenRSI-Foundation/physics-commons/issues/15711) · [Bluhm, Lancien and Nechita](https://arxiv.org/abs/2507.20600) · [Collins and Male, Theorem 1.4](https://arxiv.org/abs/1105.4345) · [Designolle](https://arxiv.org/abs/2509.10381)

## Reproduction

Run `python3 -IB check.py` in this directory with Python 3.9 or newer. Compare the [output](check.txt). The [program](check.py) uses no network access. The standard-library script verifies finite word and parity counts, the triangle partition, the Schur inequalities and a rational enclosure for the lower certificate. It does not solve the large approximating programs. The convergence proof and the error estimate are analytic. The problem is marked for expert verification. There is no official automated checker.
