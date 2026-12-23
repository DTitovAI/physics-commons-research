# PC-9649 · An exact countable PPT loss criterion and isospectral NPT states with identical marginals and different gaps

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009649/) · [Proof](proof.md) · [Internal review](review.md)

All mixed NPT states with global trace error tending to zero under completely PPT-preserving channels. The answer is a necessary and sufficient condition on state entries using a countable sequence of finite tests. No finite stopping rule is claimed.

For $d=d_A d_B$ let $z_n$ be the single SDP value in Section 1 (first three lines), combining a trace-smoothed $\kappa$ majorant and a scaled acceptance effect at error $1/(8n)$. The loss is $\inf_n n^{-1}\log_2(8d\max(1,z_n))$, positive exactly if some rational $q>1$ satisfies $8d\max(1,z_n)\ge q^n$ at every length, with polynomial-size matrix descriptions for fixed local dimensions. For each $k\ge1$, a family with the same joint spectrum and both marginal matrices realizes the $k+1$ gaps $j[1-\log_2(1+1/\sqrt2)]$, $0\le j\le k$.

The proof combines the finite-block estimate of Parentin and Ganardi with the POVM formula of Lami. A strict pass certifies an upper bound on loss. Failure at a single block is inconclusive. The antisymmetric state and its rates are due to Wang and Duan. The comparison with a reversible state and the typical-sector joint converse give the isospectral family.

[Qian and Yu #4221](https://github.com/OpenRSI-Foundation/physics-commons/issues/4221) and [#5372](https://github.com/OpenRSI-Foundation/physics-commons/issues/5372) give sufficient estimates for low noise and high-dimensional isotropic families. We use the former for a check. The new criterion is general. The related two-qubit cost calculation [#4222](https://github.com/OpenRSI-Foundation/physics-commons/issues/4222) is not needed in the proof.

[Parentin and Ganardi, Cor. S3.11](https://arxiv.org/abs/2612.27193v2) · [Lami, Thm. 1](https://arxiv.org/abs/2610.12454v2) · [Wang and Duan](https://arxiv.org/abs/1606.09421) · [Wang, Jing and Zhu](https://arxiv.org/abs/2311.10649v4) · [Kondra et al.](https://arxiv.org/abs/2607.27195) · [Ao et al.](https://arxiv.org/abs/2608.20063) · [Nielsen and Kempe](https://arxiv.org/abs/quant-ph/0011117)

## Reproduction

Run in this directory using Python 3 and the standard library only (Python 3.9 or later).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The finite checks cover matrix orbits, partial transpose, the antisymmetric-sector control, Bell and flagged examples, and the exact two-qutrit comparison. Numerical optimization was diagnostic only.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
