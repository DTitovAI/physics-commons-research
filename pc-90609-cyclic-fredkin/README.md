# PC-90609 · Complete component labels and exact ground-state degeneracy of the periodic colored Fredkin ring

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090609/) · [Proof](proof.md) · [Internal review](review.md)

Whole problem. The classification includes frozen words, mobile cores, complete reductions and all components killed by a mismatch, on numbered rings for every allowed size and color count.

Delete matched peaks cyclically. Keep the full numbered word if frozen, otherwise the cyclic core with site parity attached for even rings, or the last up parity for an empty core. These labels characterize connectivity, and a component survives exactly for an empty or single-direction core. For $A_q(m)=m^{-1}\sum_{d\mid m}\varphi(d)q^{m/d}$ the dimension is
$$
D_s(N)=2s^N+
\begin{cases}
2\sum_{j=0}^{(N-3)/2} A_s(2j+1), & N\ \text{odd},\\
2+2\sum_{j=1}^{N/2-1} A_{s^2}(j), & N\ \text{even}.
\end{cases}
$$

Commute disjoint deletions, realize a deletion schedule by moving intact peaks, and use a mobile peak to move the packed core by two sites. For even size the surviving colors form ordered pairs in the necklace count. A separate matrix trace counts all components before the mismatch penalty.

[Problem proposed by Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4601). The proposal supplies the question. No earlier solution submission to this problem was used.

[Srinivasan, Kundu and Balram, §IV](https://arxiv.org/pdf/2612.18751v1#page=13) · [Movassagh, Eq. (8)](https://arxiv.org/pdf/1609.09160v2#page=16) · [Pronko, Thm. 1](https://arxiv.org/pdf/2507.18291v2#page=5) · [Salberger and Korepin, §2.4.1](https://arxiv.org/pdf/1605.03842v1)

## Reproduction

Use Python 3 with assertions enabled in this directory.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

All 444,864 numbered words in the tests passed. The move graph was built separately from the reduction. For s = 1, 2, 3, 4 the respective length ranges are 3–10, 3–9, 3–6, 3–5. Both directions of label equivalence, survival, two deletion orders, the total component count and the kernel dimension were checked.

The tests are supplementary. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
