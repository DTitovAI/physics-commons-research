# PC-9973 · Transverse simplices for PPT entanglement with a nonseparability certificate

**Partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009973/) · [Proof](proof.md) · [Internal review](review.md)

This work is parallel in scope to [#2933](https://github.com/OpenRSI-Foundation/physics-commons/issues/2933). This is a certified representation by transverse simplices and radial extensions, including PPT boundary points. It does not furnish the requested general construction from structural constraints alone.

Given an admissible frame, barycentric weights choose a direction and a radial parameter reaches the outer PPT boundary. With the certificate imposed, the union covers all PPT-entangled states, including singular endpoints. Section 6 provides a sufficient realignment test for a restricted family and a concrete two-qutrit example. No coverage of all states by that sufficient test is claimed.

Let $S$ be the separable body. By Sections 2 and 3, existence of the gradient-quotient data is equivalent to requiring that the entire simplex miss $S$. This implicitly encodes universal nonseparability on the simplex. In $3\times3$, $K=81$, $d=80$ and $h=2K(3+3)+d=1052$. The polynomial $u$ uses $L=9^{1052}$ real coefficients, approximately $10^{1004}$. The corresponding coefficient count in [#2933](https://github.com/OpenRSI-Foundation/physics-commons/issues/2933), Section 3, is $3^5+5^5+7^5=20{,}175$. These counts concern auxiliary coefficients. Section 5 avoids the certificate only by unbounded enumeration over $k$, with no single fixed finite parameter domain supplied by that route.

[Qingyun Qian #2933](https://github.com/OpenRSI-Foundation/physics-commons/issues/2933) gives a witness-based partial result. We adapt its Section 3 gradient-quotient technique to a collision problem between a whole simplex and mixtures of products. This changes the certificate and geometry without removing the implicit nonseparability condition.

[Qian, pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/0bb166bb4312419223c05d2d06c7d1ff554c19b1/problems/PC-009973-ppt-construction/proof.md) · [Popp and Hiesmayr](https://arxiv.org/abs/2307.10727) · [Hiesmayr, Popp and Sutter](https://arxiv.org/abs/2406.13491) · [Singh and Banik](https://arxiv.org/abs/2610.19905) · [Chen and Wu](https://arxiv.org/abs/quant-ph/0205017) · [Bennett et al.](https://arxiv.org/abs/quant-ph/9808030) · [Hulpke and Bruß](https://arxiv.org/abs/quant-ph/0407179) · [Ohst et al.](https://arxiv.org/abs/2210.10054)

## Reproduction

Run in this directory using Python 3 and the standard library only (Python 3.9 or later).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact rational checks include an 80-vector frame, the Tiles central ray with ranks nine and four, and a reduced octic remainder control. The uniform quotient is justified algebraically, without assembling the enormous qutrit version.

The problem specifies expert verification and has no automatic checker. The proof states the limitations of this partial result.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
