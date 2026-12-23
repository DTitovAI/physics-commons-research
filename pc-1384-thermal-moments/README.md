# PC-1384 · Positive thermal moment compression with a certified interacting fermionic Gibbs marginal

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001384/) · [Proof](proof.md) · [Internal review](review.md)

The construction requested in PC-1384, via the controlled-approximation option for an interacting impurity class. The theorem handles a finite number-conserving impurity coupled to a compact-band free bath with a finite positive matrix measure. A cutoff estimate extends the construction to finite trace mass on the line.

With $r$ channels the first $2n$ tilted matrix moments give at most $rn$ bath modes and trace-distance bound $\lambda^2\beta^2 m\,2e^b\,2^{1-2n}b^{2n}/(2n)!$ for exact finite evaluation, where $m$ is the tilted trace mass and $b=\beta W/2$. At fixed physical parameters with polynomial-cost rational tilted moments the bit cost is subpolynomial in inverse accuracy. A continuous two-spin example gives distance below $10^{-8}$ including finite evaluation, while normalized second order misses the double occupation by more than 0.02534.

Compress multiplication by energy after centering the imaginary-time kernel. Undo the positive weight in the moment Gram matrix and use exterior powers to evaluate the reduced Gibbs trace with system blocks.

[Qingyun Qian #3046](https://github.com/OpenRSI-Foundation/physics-commons/issues/3046) gave a certified hybridization expansion and the marked-pair interpolation estimate. We use that argument with a nuclear norm on the channel kernel. Our [#5477 on PC-14393](https://github.com/OpenRSI-Foundation/physics-commons/issues/5477) uses the same block moment identity for a cavity resolvent. The addition is a positive thermal moment realization, a system-operator computation with a rational metric and an end-to-end cost estimate. Both spins exchange particles in the example.

[Trushechkin et al.](https://arxiv.org/abs/2110.01671) · [Roadmap](https://arxiv.org/abs/2504.20145) · [Strachan](https://arxiv.org/abs/2611.03089) · [Werner and Millis](https://arxiv.org/abs/cond-mat/0607136) · [de Vega et al.](https://arxiv.org/abs/1507.07468) · [Woods and Plenio](https://arxiv.org/abs/1508.07354) · [Predecessor proof](https://github.com/QingyunQian/OpenProblemHunter/blob/eaba411eb7149f813726e8ab67cd39e0e32d59d1/problems/PC-001384-fermion-mean-force/proof.md)

## Reproduction

Run in this directory using Python 3 and the standard library only (Python 3.9 or later).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The exact checks cover a singular moment array with noncommuting weights, two bath sizes and two second-order baselines. A separate floating-point check uses orthonormal orbitals.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
