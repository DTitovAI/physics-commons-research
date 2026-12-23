# PC-1203 · A guarded calculus for post-quantum observers and finite tests for common records across successive views

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001203/) · [Proof](proof.md) · [Internal review](review.md)

The construction and joint-assignment questions for generalized probabilistic theories with the specified memory operations. The calculus allows any finite nesting depth. It uses the records and comparison maps actually supplied to each observer. There are exact finite-table tests and a separate measurable extension with explicit conditional-kernel assumptions.

Each query has separate definedness and truth rules, with an exact test on the available transcript for reporting its answer. We distinguish a static joint distribution, a common law reproducing every successive readout, and agreement on nested probability verdicts. A finite column-span test enforces all path constraints with one unknown law. A partition and feasibility test handles branching formulas. Two-bit examples separate these demands. For a noisy PR memory cycle the return mismatch is $(1+v^4)/2$ even though the static tables admit a common law for $v\le 1/2$.

Compile whole experiments into supported tables. Carry only accessible information across declared switches, evaluate nested judgments by guarded recursion, then compare to a single assignment by linear span or by matching truth blocks and posterior masses.

[Qingyun Qian #2969](https://github.com/OpenRSI-Foundation/physics-commons/issues/2969) gave finite conditioning, a filter test and the box memory used here. The static joint law and the isotropic threshold are prior results. My [#5478 on PC-1202](https://github.com/OpenRSI-Foundation/physics-commons/issues/5478) used partition refinement in a specified quantum model. Here a typed language permits guarded switches between descriptions. The induction proves model-relative soundness and completeness. Two additional existence tests compare the operational tables to a model with an unknown assignment law. Related quantum cut and record work includes [#2948](https://github.com/OpenRSI-Foundation/physics-commons/issues/2948), [#4438](https://github.com/OpenRSI-Foundation/physics-commons/issues/4438) and [#2974](https://github.com/OpenRSI-Foundation/physics-commons/issues/2974).

[Vilasini and Woods](https://arxiv.org/abs/2209.09281) · [GPT memories](https://arxiv.org/abs/1904.06247) · [Logical contextuality](https://arxiv.org/abs/2502.03874) · [Global sections](https://arxiv.org/abs/1102.0264) · [Contextual fraction](https://arxiv.org/abs/1705.07918) · [Kiefer](https://arxiv.org/abs/2009.01217) · [Clerc et al.](https://www.cs.mcgill.ca/~prakash/Pubs/bisim_sim_revisited.pdf)

## Reproduction

Run in this directory using Python 3 and the standard library only (Python 3.9 or later).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact finite checks compare 59,049 guarded cases, the full path spans and verdict partitions of four two-chart examples, and the predicted return mismatch at five visibilities. The proof covers arbitrary finite depth.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
