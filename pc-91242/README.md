# PC-91242 · Fixed-point uniqueness up to a 2/9 minority share at all speeds and 1/4 for a faster or equal minority

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

A signed test at two hypothetical roots keeps the mean discrepancy of the two arrival probabilities coupled to a moving cutoff. A separate velocity-only lower bound for the arrival index improves the result when the minority is at least as fast. The argument retains the dependence between the actual arrival index and distances.

## Reproduction

Run `python3 -B check.py` here with Python 3.10 or newer and assertions enabled. The script uses the standard library. It verifies the interval inequalities in §§6–8 and checks the orientation of short prefixes separately. Compare [check.txt](check.txt).

## Scope and provenance

Partial result for the stated velocity proportions. No finite gap moments are required. More balanced cases remain outside this proof.

[Xinglang Zhang and Zhiqing Cui, problem proposal #11094](https://github.com/OpenRSI-Foundation/physics-commons/issues/11094) · [Junge and Lyu, The phase structure of asymmetric ballistic annihilation](https://arxiv.org/abs/1811.08378) · [note of Zhang and Cui](https://github.com/DelicateNorman/asymmetric-annihilation-threshold/blob/63cf68602d8530ce6c0ae00ffc8ffe2bf4c1e8e2/proof.md) · [Sun](https://github.com/DavetheSlayer/physics-commons-solutions/blob/7d4d431b3b55a870bbb544f624813c99affe56eb/pc-91242/proof.md) · [Ma](https://github.com/yuema137/physics-commons-tasks/blob/df6ac9daa30f8535850b071cf3f4adbfbfb98390/results/pc-091242-arrival-scale/arrival-scale.md) · [Kuang](https://github.com/fykuang02/open-problem/blob/7ff66295e563633973161780f33f203cac5ab081/problems/PC-91242/README.md) · [Qian](https://github.com/QingyunQian/OpenProblemHunter/blob/adc981a8e77893433816d59d37031fe1ba429db7/problems/statistical/PC-091242-all-speeds-stopped-arrivals/submission/solution.md) · [Xie's proof](https://github.com/zqxie77/physics-commons/blob/0588ebe65415b85f4a399a3c462776bc0eeec4c5/solutions/zqxie77/PC-91242/submission/proof.md)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
