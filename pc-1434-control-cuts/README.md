# PC-1434 · Short quantum control descriptions for tree libraries and bounded active width

**Partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001434/) · [Proof](proof.md) · [Internal review](review.md)

The structural classification is for commuting diagonal projectors on nested or disjoint tree blocks, including transfer from a prescribed input. The comparison uses a common time cap $T=4$, with $2N-1$ channels for a full binary tree. A separate sufficient compression theorem applies at bounded active width, including nonconvex control sets. We do not classify general noncommuting libraries or settle the suggested polynomial dynamical Lie algebra dimension question.

Tree cuts characterize robustly short descriptions within the specified diagonal model. A directed cut count compares libraries for gates and unrestricted state transfers. A weighted variant treats fixed inputs. With the same reachable sets and time cap, two balanced trees can require one versus at least $N/2$ addressed amplitudes for a phase flip. Under polynomial bounds in $\log N$ on active width, addressing cost, time and instantaneous norm, sampling and rounding compress reachable evolutions even for a nonconvex union of control boxes, under the encoding assumptions of Section 3. The two criteria without an explicit bit budget are reformulations in terms of single-pulse operators.

Theorem 1 sums over admissible lists with Kraft weights and takes a limit as $p$ grows to recover the mass at a closed tolerance. Theorem 2 uses continuous small-ball probabilities. The tensor matrices can have side length $N^{2p}$ for states and up to $N^{2Np}$ for gates. Neither test supplies a general structural property of targets and Hamiltonians that resolves the question. Theorems 3 and 4 classify only the tree model. Theorem 5 gives a sufficient regime under simultaneous width and resource bounds.

[Bo Chen #3011](https://github.com/OpenRSI-Foundation/physics-commons/issues/3011) gives finite-budget tests, interval averaging and separations including an order embedding. Following its partial scope, we distinguish the concrete tree classification and the bounded-width compression argument from the reformulations in Theorems 1 and 2.

[Jacobs](https://arxiv.org/abs/1304.0819) · [Kökcü et al.](https://arxiv.org/abs/2104.00728) · [Larocca et al.](https://arxiv.org/abs/2109.11676) · [Oszmaniec et al.](https://arxiv.org/abs/2007.10885) · [Previous proof](https://github.com/bochencs/pc1434-open-loop-quantum-control-characterization/blob/9bad510517efb35090658a35eca60a19758f8c39/PROOF.md)

## Reproduction

Run in this directory using Python 3 and the standard library only (Python 3.9 or later).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Direct checks cover all sign masks through eight leaves, directed widths through 256 leaves, a finite resolvent, a bad eigenvalue and dyadic phase compression.

The problem specifies expert verification and has no automatic checker. The proof states the limitations of this partial result.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
