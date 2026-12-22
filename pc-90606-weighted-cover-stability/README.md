# PC-90606 · All fugacities in degree two with a pressure deficit off the extremal components

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090606/) · [Proof](proof.md) · [Internal review](review.md)

The case $d=2$ of Conjecture 1.2(ii) at every uniformity and every nonnegative fugacity, including even $r\ge6$, with an explicit stability estimate at each fixed positive fugacity. This does not settle general $r,d\ge3$.

For every simple $r$-uniform two-regular hypergraph on $n$ sites and every $\lambda>0$, let $n_*$ count sites outside components isomorphic to $H_{r,2}$. For an explicit $0<q(r,\lambda)<1$ the bound is
$$
 Z_G(\lambda)\le Z_{H_{r,2}}(\lambda)^{n/(2r)}q(r,\lambda)^{2n_*/r}.
$$
Equality in the original positive-fugacity inequality therefore occurs exactly on unions of the canonical components.

The weighted dual extends the regional method of Sarantis, Tetali and Zheng and the induced-cycle reduction of Ferudun. A fourth-moment comparison handles closed odd cycles. For stability a two-by-two minor forces a uniform loss in disjoint contractions of neighboring pair tensors, and the same loss passes through doubled odd regions.

[Problem proposed by Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4473). The proposal supplies the question. No earlier solution submission to this problem was used.

[Sarantis, Tetali and Zheng, Conjecture 1.2(ii) and Theorems 1.8–1.9](https://arxiv.org/abs/2609.17468v1) · [Ferudun, induced-cycle reduction](https://eulersolve.org/papers/owr-17464-019/paper.pdf?v=8799bd763e2b) · [Chang, Fang, Gao and Yang, Theorem 1.2](https://arxiv.org/abs/2611.15486)

## Reproduction

Use Python 3 with assertions enabled in this directory.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact integer comparisons cover 8,632 labeled dual graphs at five activities plus separate odd-cycle and bridge tests. The script checks the sharp inequality and equality cases.

The tests are supplementary. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
