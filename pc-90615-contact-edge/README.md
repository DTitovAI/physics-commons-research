# PC-90615 · Extinction at rate 1.58 for the contact process on the line and a 25-site comparison limit

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090615/) · [Proof](proof.md) · [Internal review](review.md)

Extinction side, partial progress. The requested $\lambda_c\ge1.60$ and the alternative survival target $\lambda_c\le1.90$ are not established.

For unit recovery rate and rate $\lambda$ per occupied neighbour, $\lambda_c\ge79/50=1.58$, improving the 1.5517 lower bound cited on the card. A filled-tail comparison with 25 tracked sites behind the right edge has corrected drift at most $-1/2500$ at 1.58 and at least $1/2500$ at 1.581. The latter inequality rules out nonpositive drift from any bounded additive correction for this comparison or shorter filled windows at 1.60.

The proposal reports an unaudited numerical pilot near 1.5627. Here an approximate Poisson solve generates a rounded correction. A separate integer loop verifies the two inequalities and positive slopes on every word. Coupling to two reflected upper processes gives an exponential extinction estimate.

[Problem proposed by Yue Ma](https://github.com/OpenRSI-Foundation/physics-commons/issues/4912). The proposal supplies the question. No earlier solution submission to this problem was used.

[Sudbury, abstract](https://doi.org/10.1239/jap/1011994194) · [Konno, lecture notes](https://www.math.kobe-u.ac.jp/publications/rlm03.pdf) · [Konno on approximations](https://arxiv.org/abs/0704.0019) · [Swart on graphical constructions](https://arxiv.org/abs/1703.10007)

## Reproduction

Run in this directory using Python 3 and a 64-bit system with a C++17 Clang or GCC compiler and about 2 GiB of available memory plus system overhead.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The C++17 program constructs the vector in memory and checks all 33,554,432 states with 64-bit integer arithmetic. The floating-point residual is never an acceptance test.

The finite inequalities are part of the proof. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
