# PC-664 · A deterministic spin chain with charge-resolved strong diagonal ETH

This theorem is confined to a single-head sector. Head density tends to zero as the size increases. There are nonthermal eigenstates outside this sector. The claim is the written concrete-model existence alternative with the specified four charge values.

[Supplement to §3](sector.md) · [count program](exhaustion.py) · [output](exhaustion.txt). An independent count of all compatible words equals the length of the enumerating tour at each weight. The unit shift is needed for labelled sites. The original theorem and proof file are unchanged.

**Proposed full answer to the written concrete-model alternative, within the specified charge resolution.** This is a mathematical submission for review. It does not solve the registered tilted-field Ising instance.

[The proof](proof.md) gives one fixed translation-invariant interaction on a ring, 35 levels per site, range at most five sites. The sector fixes the numbers of two delimiters and of a moving head, and the number of incompatible bonds, all equal to one. These four charges are sums of one-site or two-site densities. No location, orbit, weight, energy eigenstate or momentum is selected. The local rule realizes a reversible counter with two registers. One register sets an extensive band centre. The other turns the binary carries into phases which suppress coherences even for a weight-preserving exchange in the first register.

Every interior energy density admits exponentially many states. For any fixed interval the trace norm error of each individual eigenstate relative to the limiting local state is bounded by a constant times $L^{-1}+\delta_L$. The local limit agrees with that of the fixed-charge canonical ensemble. Section 9 gives a two-phase almost-everywhere extension without a rate.

The sector is dilute in heads and delimiters. In this sector the moving part has bounded norm, and at fixed weight the dynamics run on a long cycle. Unrestricted ETH fails in the same model. There is no claim about a generic spin chain. [The companion theorem](bands.md) constructs coherent nonthermal subspaces in exponentially narrow bands for every momentum, despite the thermal behaviour of every exact eigenstate there.

## Reading and verification

- [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-664) and [official task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-000664).
- [Main theorem and proof](proof.md), [resolution test](bands.md), [scope and internal audit](audit.md).
- [Definition](model.py) and five standard-library programs. The commands and expected outputs are in [the audit](audit.md).
- [Official checker output](check_output.txt) records the missing Lean solution for the different Ising target. No positive formal verdict is claimed.
- [Work log](log.md), [selected technical record](trace.jsonl), [file digests](SHA256SUMS).

Denis Titov · Independent researcher. AI assistance with mathematical work, checks and presentation is described in the work log. Text and data under CC BY 4.0, code under Apache-2.0.

