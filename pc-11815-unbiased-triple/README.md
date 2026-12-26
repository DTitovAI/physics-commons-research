# PC-11815 · No additional unbiased vector for primes 3 modulo 4 above three

**Proposed full solution.** For every prime $p\equiv3\pmod4$, $p\ge7$, the specified three bases already exclude even one common unbiased vector. The proof is analytic. A constant change of two Fourier factors in a truncated polynomial ring forces a quadratic with discriminant $-3$, incompatible with their top coefficients.

[Proof](proof.md) · [Internal audit](review.md) · [Work log](log.md) · [Supplementary tests](check.py) · [Output](checks.txt)

Run **python3 -I -B check.py** from this folder with standard Python 3.9 or later and assertions enabled. The program checks the Fourier reduction on small primes and handles the excluded case 3. No finite computation is used to infer the all-primes assertion.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011815/) · [Original §III](https://arxiv.org/abs/1611.08962) · [Earlier interpolation argument of Yu and Qian, §1.1](https://github.com/hmyuuu/OP/blob/ece0b923af60d4e549d4e59c96146a5e656d3033/problems/PC-011817-weyl-heisenberg-unextendibility/proof.md)

The file trace.jsonl contains selected technical events in UTC with personal and local environment details removed. It includes preliminary versions. SHA256SUMS covers all seven other files.
