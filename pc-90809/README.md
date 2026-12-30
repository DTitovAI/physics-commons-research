# PC-90809 · Two exact regions and a smaller error for three lowest eigenvalues of decomposable maps

Denis Titov (DTitovAI) · proposed partial result, for expert review.

[PC-90809 · Is transposition the most negative positive map on every pure state?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90809) · [Proposal #6353](https://github.com/OpenRSI-Foundation/physics-commons/issues/6353) · [Pinned proof of #6426](https://github.com/sultan11th/physics-commons-research/blob/866c7b014bd0b919222010fd57482be4a1fe3eff/pc-90809/proof.md)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

For decomposable trace-preserving maps, all output dimensions and $m\ge4$, write $F_3=-(w_1+w_2+w_3)$ and $(a,b,c)=(s_2,s_3,s_4)/s_1$. With $d=\min(1,ab/c)$, taken as 1 for $c=0$, we prove $F_3-R_3\le s_1^2 c(d+c-a-b)_+\le s_1^2d^2/16$. For $m=4$ we sharpen the error to $s_1^2(\min\{c,ab\}-c(a+b)/(1+c))_+\le 0.051s_1^2$. This proves the conjectured inequality when $1+c\le a+b$, and in four dimensions also when $c(a+b-ab)\ge ab$.

## Relation to prior work

The starting point is [Y. Sultan Abylkairov, #6426](https://github.com/OpenRSI-Foundation/physics-commons/issues/6426), especially the two-level comparison and star bound in §7. Corollary H leaves an additive error at most $(5\sqrt5-11)s_1^2/2$. The bounds of [#6854](https://github.com/OpenRSI-Foundation/physics-commons/issues/6854), [#9021](https://github.com/OpenRSI-Foundation/physics-commons/issues/9021) and [#12502](https://github.com/OpenRSI-Foundation/physics-commons/issues/12502) include the separate three-input target. Here the new step is to vary the low value with the active pair and match its first two moments. In four dimensions complementary pairs transfer the construction to the opposite region.

Please check the sign of the diagonal comparison in §2, the second moments in (5) and the diagonal budgets after complementation in §5. The method has an obstruction at $c=ab$ for $0<b\le a<1$. This is a limit of the proof technique. The middle region of the second target and the general question remain open here.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3.9+ with its standard library. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

The rational check reconstructs the coefficients and diagonal budgets or checks limiting formulas on 4,495 ordered ratio triples. It also verifies a bracket for the uniform constant and tests the scalar inequality. The argument for arbitrary dimensions is analytic. The catalogue lists expert review and provides no automatic checker.
