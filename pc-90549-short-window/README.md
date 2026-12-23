# PC-90549 · Small controls miss arbitrarily close unit targets for every pi < T < 3pi/2

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090549/) · [Proof](proof.md) · [Internal review](review.md)

Does the ground state with a single step actuator reach every nearby physical unit state in the specified weighted space, including phase, for every $T>\pi$ and every positive control budget?

No. For each $\pi<T<3\pi/2$ there is a positive budget and a single excited direction, depending on the horizon but independent of the control, such that every sufficiently small positive multiple gives a physical unit target unreachable within that budget. The targets converge in $Y$ to the free endpoint. This refutes the stated universal quantifier. The proof does not decide $T=3\pi/2$ or large-control reachability.

In a moving Hermite window the full propagation reduces to two explicit phase factors with coordinate errors uniform on an entire small $L^2$ ball. For short horizons the two time copies have a determinant zero depending on the unknown control. Countably many disjoint frequency packets in one finite-cost target test all these possible zeros. A separate packet family uses the exact delay relation forced when the shift vanishes identically.

[Proposal #3871](https://github.com/OpenRSI-Foundation/physics-commons/issues/3871). Qingyun Qian and Huai-Ming Yu establish a regularity obstruction and control in projection in [#4838](https://github.com/OpenRSI-Foundation/physics-commons/issues/4838), then full-mode reachability for $T>3\pi/2$ in [#5400](https://github.com/OpenRSI-Foundation/physics-commons/issues/5400). We use their intermediate weights and the high-frequency half-circle kernel. Neither a loss of regularity nor failure of a particular control construction excludes reachability by other controls.

[Boussaïd and Duca, §5](https://arxiv.org/abs/2504.16641) for the linear moment setting. Related control literature consulted for comparison: [Beauchard and Laurent](https://arxiv.org/abs/1001.3288), [Beauchard and Pozzoli](https://arxiv.org/abs/2407.05698). The proposal and earlier contributions are linked above.

## Reproduction

Run in this directory using Python 3 and the standard library only.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The standard-library script tests the limiting entries by Hermite recurrence, the ray phases at 84 centers, the real and complex determinant tests, an incorrect-fold control and packet normalization. These finite diagnostics do not establish the infinite-dimensional theorem.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
