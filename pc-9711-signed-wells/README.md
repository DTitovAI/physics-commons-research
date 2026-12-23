# PC-9711 · A signed cell-mass criterion for the planar Weyl law and the exact excess from compensated wells

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009711/) · [Proof](proof.md) · [Internal review](review.md)

The necessary and sufficient condition in the question for all real integrable potentials on the plane, using the stated variational index on smooth compactly supported tests. This includes sign changes and does not require angular regularity or an operator realization.

Theorem 1 gives an explicit scalar recursion on signed square masses. The Weyl law holds iff the iterated limit of $s H_N(s)$, first in the dyadic resolution $N$ and then as $s$ tends to zero through reciprocal integers, equals $\int V_-/8$. The mass inputs tolerate total absolute error $o(1/\log N)$. Theorem 2 gives both upper and lower asymptotic coefficients for shrinking signed wells. The excess is governed by the positive root of a two-mode matrix. At exact compensation the relevant scale changes from mass times a logarithm to mass times its square root. Examples have zero, finite positive or infinite excess.

Use energy-normalized sine columns, a regularized positive-part filter, a trace-norm quadrature bound and a converse via scaled measures. For the wells, isolate the capacitary and neutral modes and bound the tails of the remaining forms.

[Qingyun Qian #2976](https://github.com/OpenRSI-Foundation/physics-commons/issues/2976) gave a logarithmic determinant criterion for the purely attractive class and an excess formula for attractive disks. The new criterion uses signed cell totals on prescribed grids and covers the sign-changing case. The new geometric family has a compensating shell. Dropping that shell can give infinite index at every coupling even when the signed potential satisfies the ordinary law.

[Laptev and Solomyak](https://arxiv.org/abs/1201.3074) · [Radial case](https://arxiv.org/abs/1108.1002) · [Frank and Laptev](https://arxiv.org/abs/1712.03167) · [Frank on Weyl asymptotics](https://arxiv.org/abs/2202.00323) · [Lieb–Thirring survey](https://arxiv.org/abs/2007.09326) · [Prior proof](https://github.com/QingyunQian/OpenProblemHunter/blob/23c75da4b0d21aa6a4d3e5e87db265655430b2d7/problems/PC-009711-weyl-tails/proof.md)

## Reproduction

Run in this directory using Python 3 and the standard library only (Python 3.9 or later).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Six finite filters were compared with flat and rank-two data. The checks also cover the radial energy, nine signed blocks and fifteen counts with strict thresholds. The limit arguments are analytic.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
