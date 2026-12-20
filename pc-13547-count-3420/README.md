# PC-13547 · Thermal learning on an unknown interaction graph

**Corrected version.** [What changed and why](correction.md) · [Selected verification runs in UTC](validation.jsonl) · [File hashes](SHA256SUMS). The record contains the final reruns with outputs only. The original development records remain at the earlier links.

Denis Titov · Independent researcher

For fixed positive known inverse temperature and fixed locality and degree, I propose an algorithm learning all Pauli coefficients in maximum norm within $\epsilon$ with probability at least $1-\delta$. It uses $O(\epsilon^{-2}\log(2n/\delta))$ copies and polynomial processing, including on graphs with rapid volume growth. It allows adaptive circuits within individual copies and may have very large constants.

Read the [main proof](proof.md) and the appendices on [linear resolution](resolution.md), [locality and simulation](measurement.md) and [simultaneous sampling](schedule.md). A bounded number of queries in a mathematical game enforces enough local consistency. Truncation is applied to differences at the current error scale. A common baseline is measured using disjoint local controls and inverse probability weighting.

The [source comparison and internal audit](review.md) cover Chen–Anshu–Nguyen, Bergamaschi, Lewis–Tang–Wright, Liston and my known-list argument in PC-13546. The simulation references appear in the [technical estimates](measurement.md). The work is submitted for mathematical review. No practical implementation of the full asymptotic algorithm or formal verification is claimed.

Run the following from this directory with Python 3 and NumPy to reproduce the finite diagnostics. Tested with Python 3.12.14 and NumPy 2.3.5.

    python3 -B check.py

Compare [expected output](checks.txt). See the [work log](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/log.md), [selected technical record](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/trace.jsonl) and [file hashes](SHA256SUMS).
