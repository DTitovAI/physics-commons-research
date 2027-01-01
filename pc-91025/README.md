# PC-91025 · Every first block beyond the hopping range and a quartic compression comparison

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

A pair of scalar supporting slopes controls the cubic correction in an entropy integral. In the first size above the hopping range a rank-one determinant identity controls all the remaining powers. The second range uses a frame of singular vectors. The definitions and precise ranges are given in §1.

## Reproduction

Run `python3 -B check.py` here with assertions enabled and Python 3.10 or newer. Standard library only. Compare with [check.txt](check.txt). The script checks the rational enclosures in §§2–5. The matrix reduction itself is analytic.

## Scope and provenance

The two ranges leave the general finite-size inequality open. The certificate bounds the full tail independently of the dimension. No extrapolation in block size is used.

[Xinglang Zhang and Zhiqing Cui, problem proposal #9153](https://github.com/OpenRSI-Foundation/physics-commons/issues/9153) · [Carrasco et al., A duality principle for the multi-block entanglement entropy of free fermion systems](https://arxiv.org/abs/1701.05355) · [note](https://github.com/DelicateNorman/fermi-block-entropy/blob/bc0b894c7cba5ba9a27c1be3512788ffd946a5f3/proof.pdf) · [Qian's compression and determinant representation](https://github.com/QingyunQian/OpenProblemHunter/blob/e04af41689b8b5a290ff2fb8ff812f9084ea820d/problems/PC-091025/proof.md) · [Kuang](https://github.com/fykuang02/open-problem/blob/11d973c9649c08559271ccb1d6b40acf7d7a0541/problems/PC-91025/README.md) · [Ma](https://github.com/yuema137/physics-commons-tasks/blob/0a2216c61a0655818ec22d635ca05ecb25f37bef/results/pc-091025-six-block-entropy/six-block-entropy.md)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
