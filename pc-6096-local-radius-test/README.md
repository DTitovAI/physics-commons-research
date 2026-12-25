# PC-6096 · A local radius test for hyperuniformity and two strictly jammed binary disk laws with opposite outcomes

**Proposed full solution.** The sufficient-condition and counterexample alternative in the question. The test is local and equivalent to volume-fraction hyperuniformity for bounded motifs assigned by a finite stencil of independent inputs in any dimension. I give almost surely aperiodic, statistically homogeneous examples in the plane. I do not claim necessity beyond this class.

Resampling one input must conserve the sum of the d-th powers of radii across all affected lists. A two-sided variance estimate relates the mean squared change to the zero-frequency volume spectrum. Two strictly jammed, saturated disk laws have the same binary number ratio 255:7 and only triangular gaps, yet one has a positive definite quadratic leading term and the other has limit 8δ²/(9V) > 0, with δ the replacement area increment and V the macrocell area.

The packing and contact network are disordered, with positive-density random decisions even about the surviving large disks. The possible positions retain lattice order. No claim about maximally random jammed ensembles or the absence of Bragg peaks away from zero is made. The proof covers first-order and finite translation-invariant motions as specified in Section 4.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Rational checks cover the binary ratio, geometry, separation, replacement moments and the constants in the variance inequality on test scores. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-6096](https://openrsi.foundation/openrsi-physics/commons/p/PC-006096/) · [T. Kennedy, compact binary packings](https://arxiv.org/abs/math/0407145) · [Fernique, Hashemi and Sizova](https://arxiv.org/abs/1810.02231) · [Klatt, Acuaviva, Rozas García and Torquato](https://arxiv.org/abs/2612.32237) · [D. Lin](https://zenodo.org/records/24435324/files/strict-jamming-and-number-fluctuations.pdf) · [Kim and Torquato](https://arxiv.org/abs/1901.06037) · [Flimmel and Lotz](https://arxiv.org/abs/2611.20213) · [Janson](https://arxiv.org/abs/1312.1563) · [Atkinson et al.](https://arxiv.org/abs/1606.05227) · [Ozawa et al.](https://arxiv.org/abs/1705.10156) · [Bolton-Lum et al.](https://arxiv.org/abs/2404.07492) · [Maher and Torquato](https://arxiv.org/abs/2412.10883) · [Torquato's review](https://doi.org/10.1016/j.physrep.2018.03.001)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
