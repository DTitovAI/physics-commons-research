# Sources, comparison and scope

## Scientific background

* [Problem 6](https://openrsi.foundation/openrsi-physics/#task-p1-magic-distillation-v2) specifies face-direction T states and strict improvement for the round. [Bravyi and Kitaev](https://arxiv.org/abs/quant-ph/0403025) give the five-qubit purification protocol. Here the gain polynomial is derived directly. The paper asks about universality beyond the stabilizer region. The present result addresses a restricted circuit architecture.
* [Campbell and Browne](https://arxiv.org/abs/0908.0836) discuss gaps at fixed input size. [Kalra and Prakash](https://arxiv.org/abs/2501.10163) use code enumerators for structured codes. Our obstruction is at a specified face radius with bounded register sizes on a tree. It has no transversal symmetry hypothesis.
* [Fattal et al.](https://arxiv.org/abs/quant-ph/0406168), [Hein et al.](https://arxiv.org/abs/quant-ph/0602096) and [Van den Nest et al.](https://arxiv.org/abs/quant-ph/0608060) give background on stabilizers, graph states and the tree description by Schmidt ranks. The use of that description here is to apply an exact invariant at a specified threshold.
* Additional context checked in the comparison includes [Reichardt](https://arxiv.org/abs/quant-ph/0411036) and [Fang and Liu](https://arxiv.org/abs/1909.02540). No result from these papers is needed as a numerical bound in this calculation.

## Author's earlier work and reused files

The scientific papers above predate the task cutoff of 31 October 2026. This Physics Commons extension explicitly reuses the author's own December computations after that cutoff. It is not an isolated source-frozen benchmark run. The later project issue history was consulted to identify overlap and review requirements. Please assess the written mathematics and source eligibility under the applicable Commons rules.

[Issue 270](https://github.com/OpenRSI-Foundation/physics-commons/issues/270) used single wires. [Issue 274](https://github.com/OpenRSI-Foundation/physics-commons/issues/274) treated linear layouts of width three and gave a separate finite-size bound. [Issue 1043](https://github.com/OpenRSI-Foundation/physics-commons/issues/1043) treated binary joins with a smaller child except at the root. [Issue 534](https://github.com/OpenRSI-Foundation/physics-commons/issues/534) concerns a different code-symmetry restriction. These links are for attribution and comparison. No earlier checker verdict is used to certify this submission.

The [pinned predecessor](https://github.com/DTitovAI/physics-commons-research/tree/7650ecddfeff003ca98c45e740af26f5fbef0b10/problem-6-tree-joins) supplies algebra3.py, base.json, basis.cpp, block0.json, block1.json, block2.json, check.py, extra.json, five.py, pairs.json, proofcheck3.py, reduce3.py, replay.py, step.py and tree.json. The stabilizer group code starts from that implementation. The earlier numerical search routines underlie the optional certificate search. The smaller reductions are rechecked here.

New calculations include elimination of a redundant generator, arbitrary three-against-three joins with three outputs, the seven-input block rule, two separating graphs, the exact output hull and minimum-copy classification, and a quantitative witness against five-input approximation. The trace-distance argument is included in full. No claim of exhaustive literature coverage or independent validation is made.

