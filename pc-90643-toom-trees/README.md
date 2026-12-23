# PC-90643 · A rigorous lower bound of 1/613 on the critical noise of Toom’s North-East-Centre rule

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090643/) · [Proof](proof.md) · [Internal review](review.md)

The explicit partial milestone p_c ≥ 1/1000 in the independent one-sided error model. The primary target 1/100 and all higher milestones remain open in this work.

I obtain p_c ≥ 1/613, improving the published 1/12000 comparison bound of Swart, Szabó and Toninelli. The probability of zero at the origin is at most 8750/148959 < 0.059 for p ≤ 1/613, uniformly over all-one starting horizons and in the maximal trajectory. Parameter tuning alone cannot reach 1/100 in the displayed scalar recursion.

After the three-colour component splitting of Swart, Szabó and Toninelli, contract a shortest matching and keep only a directed tree on distinct error sites. Two length budgets pay for displacement weights. Removing slot ambiguity improves the count. A rational supersolution bounds the sum uniformly in depth.

[Proposal #4990](https://github.com/OpenRSI-Foundation/physics-commons/issues/4990) by Yue Ma. I found no prior Commons solution under this number. My earlier [Sweep work #5335](https://github.com/OpenRSI-Foundation/physics-commons/issues/5335) motivated counting trees on distinct errors. Here a separate construction projects three pole matchings to such a tree and supplies its displacement costs.

[Swart, Szabó and Toninelli on random contours](https://arxiv.org/abs/2501.09660) · [Their graph construction](https://arxiv.org/abs/2202.10999) · [Hartarsky and Szabó](https://arxiv.org/abs/2203.16366)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks exact arithmetic, 50,421 local cost cases, finite overlap sums, all 1,024 three-layer error masks and 600 deeper examples with forced errors at the last layer.

The small cases probe the comparisons in the argument. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
