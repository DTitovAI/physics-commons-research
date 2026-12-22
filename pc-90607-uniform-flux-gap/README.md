# PC-90607 · A flux-proportional first gap for h at least one, a small-field wedge and momentum circles

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090607/) · [Proof](proof.md) · [Internal review](review.md)

Guo’s Conjecture 1 on the first direct gap of the infinite Chern band model. The bounds hold at every momentum in the two parameter ranges below, with no rationality condition on the flux.

For the exact infinite fiber and $0\le B<\pi$ I obtain
$$
 E_2(k)-E_1(k)\ge
 \begin{cases}
 \cos(B/2)/400000 & h\ge1,\\
 h/32 & 0<h\le1,\quad B\le h/2 .
 \end{cases}
$$
If either momentum coordinate is integral, the lowest level is simple for every $h>0$ and every flux. The first bound stays positive up to arbitrarily small $\pi-B>0$, where an additive $O(h^{-2})$ remainder alone need not certify a gap.

A three-row minor of the four-corner Schur complement retains the common factor $\cos(B/2)$ by bounding the first absolute area moment of exterior walks. A separate twisted-circle comparison and a symmetric gauge give the small-field estimate. Positivity after a partial Fourier transform handles the two momentum circles.

[Problem proposed by Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4485). The proposal supplies the question. No earlier solution submission to this problem was used.

[Guo, Appendix A.2](https://arxiv.org/pdf/2610.21462v2#page=33) · [Guo and Zworski, Theorems 2–3](https://arxiv.org/pdf/2605.08481v2#page=5) · [Tan and Devakul](https://arxiv.org/abs/2403.04196) · [Ozawa, Price and Carusotto](https://arxiv.org/abs/1411.1203) · [Related work on the momentum-space Hall effect](https://arxiv.org/abs/1602.07523v2)

## Reproduction

Use Python 3 with assertions enabled in this directory.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The integer certificate rounds upward at each step through length 24, then includes an analytic geometric tail for all longer walks. The normalized minor margin exceeds 1/40.

The tests are supplementary. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
