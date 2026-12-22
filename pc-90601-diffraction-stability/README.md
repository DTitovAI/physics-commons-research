# PC-90601 · Dimension-free stability on the PSD cone with logarithmically many coded diffraction masks

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090601/) · [Proof](proof.md) · [Internal review](review.md)

The entire assertion of PC-90601, corresponding to the first question of Cai, Jin, Wu and Xia in Section VIII. The original unit wavefront is fixed in advance. The competitor may depend on all masks.

For every fixed admissible bound $M$ and probability exponent $\omega$, for large enough $n$ and $L\ge b\log n$, the following holds with probability at least $1-4n^{-\omega}$ simultaneously for all $X\succeq 0$:
$$
\frac{1}{nL}\sum_{\ell,k}|a_{\ell k}^*(X-xx^*)a_{\ell k}|\ge c_1\|X-xx^*\|_F.
$$
Thus the squared lower bound in Theorem 2 improves from $c_0/\log^4(2n)$ to a positive dimension-independent constant $c_1^2$. All constants may depend on $M,\omega$. The statement includes unrestricted rank and trace.

Control the energy on any small fixed fraction of rows by sorting a grid vector into dyadic blocks. Bound the squared tail using a gradient several blocks back and sum the recent differences. A conditional supremum over all remaining directions makes the probability cost depend on the shorter prefix. A truncated tangent estimate and bounded dual weights then give the PSD result.

[Problem proposed by Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4452). The proposal supplies the question. No earlier solution submission to this problem was used.

[Cai, Jin, Wu and Xia, Theorem 2 and §VIII](https://arxiv.org/pdf/2609.30825v1#page=36) · [Huang and Li](https://arxiv.org/abs/2608.02450) · [Huang, Wen and Zhang](https://arxiv.org/abs/2509.10300) · [Huang and Wang](https://arxiv.org/abs/2610.18021v1)

## Reproduction

Use Python 3 with assertions enabled in this directory.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Verified two fourth-moment identities on the complete 625-mask support of one four-coordinate example, 234 block decompositions, 166,572 rowwise Taylor tests and 13 PSD decompositions. The finite checks are supplementary.

The tests are supplementary. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
