# PC-9973 · All bipartite PPT-entangled states from transverse simplices with finite quartic incidence data

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009973/) · [Proof](proof.md) · [Internal review](review.md)

The all-dimension and all-rank construction, including singular partial transposes, with a fixed finite algebraic parameter domain for each pair of local dimensions.

With $N=mn$, a frame of $N^2-1$ independent traceless matrices specifies a transverse simplex disjoint from the separable body by a finite coefficient identity for a balanced sum of $N^2$ products. Free squared weights select a ray and an algebraic scalar gives its outer PPT endpoint, which is included. These polynomial images cover exactly all PPT-entangled states, and a separate rational-net construction generates a covering supply of frames.

The incidence data are independent of the chosen weights and output distance. The proof uses no universal witness test or elimination on the output entries. The term count is very large. The additional rational-net route uses unbounded enumeration and does not replace the fixed-size algebraic proof.

[Qingyun Qian #2933](https://github.com/OpenRSI-Foundation/physics-commons/issues/2933) already covered all ranks with a block-positivity witness. We credit and adapt the gradient quotient argument of its Section 3. Our uniform construction uses a primal collision of two quartic maps for an entire simplex and requires no block-positive operator.

[Qian, pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/0bb166bb4312419223c05d2d06c7d1ff554c19b1/problems/PC-009973-ppt-construction/proof.md) · [Popp and Hiesmayr](https://arxiv.org/abs/2307.10727) · [Hiesmayr, Popp and Sutter](https://arxiv.org/abs/2406.13491) · [Singh and Banik](https://arxiv.org/abs/2610.19905) · [Chen and Wu](https://arxiv.org/abs/quant-ph/0205017) · [Bennett et al.](https://arxiv.org/abs/quant-ph/9808030) · [Hulpke and Bruß](https://arxiv.org/abs/quant-ph/0407179) · [Ohst et al.](https://arxiv.org/abs/2210.10054)

## Reproduction

Run in this directory using Python 3 and the standard library only (Python 3.9 or later).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact rational checks include an 80-vector frame, the Tiles central ray with ranks nine and four, and a reduced octic remainder control. The uniform quotient is justified algebraically, without assembling the enormous qutrit version.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
