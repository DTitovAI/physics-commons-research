# PC-90633 · Finite support and exact one-use optimality for energy-limited bosonic phase-diffusion sensing

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090633/) · [Proof](proof.md) · [Internal review](review.md)

Whole problem for the SLD Fisher information of the diffusion variance under the stated average energy budget, including adaptive strategies and ancillas.

At any finite $E,\gamma>0$ and any call count $r$, the optimum QFI divided by $r$ equals the best one-use value, attained with a single-mode pure probe of finite Fock support. Sections 1 and 5–7 give a finite semidefinite program, a terminating sufficient cutoff and an independent error estimate for shorter truncations. In particular for $e^{-\gamma/2}\le 1/32$ and $0<E\le 1/8$, the rate equals $E(1-E)/(e^\gamma-1)$ using only levels zero and one.

A real Gram derivative makes the new tangent orthogonal to the transported derivative in each adaptive call. A dyadic bound controls the operator realizing a finite-head optimum even near vanishing populations. A positive deficit relative to the wrapped phase information forces a strictly positive energy price, which absorbs every omitted level.

The question was proposed in [issue 5033](https://github.com/OpenRSI-Foundation/physics-commons/issues/5033). No earlier solution of this card was found in the comparison.

[Huang, Lami and Wilde](https://arxiv.org/abs/2402.05793) · [Ratini, Carretta and Albarelli, §III](https://arxiv.org/abs/2610.32724) · [Zhou and Jiang](https://arxiv.org/abs/2003.10559) · [Pirandola and Lupo](https://arxiv.org/abs/1609.02160) · [Huang et al.](https://arxiv.org/abs/2603.19911) · [Khabbazi Oskouei et al.](https://arxiv.org/abs/2407.14935) · [Arqand and Smith](https://arxiv.org/abs/2610.13854)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Rational checks compare 45 one-call instances, 27 sequential controls and 16 head certificates and include a failing extension with an incorrect cross block.

The exact small cases probe the comparisons in the argument. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
