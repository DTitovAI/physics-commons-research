# PC-8825 · When a leaky billiard remembers its preparation, with an exact disk-pair rank test for large openings

**Proposed full solution.** The conditions for a common limiting law and preparation-dependent contributions. The general criterion uses joint survivor statistics. The geometric theorem concerns finite openings defined by allowed flights between small disks in a planar periodic dispersing billiard, including reducible and periodic trapped dynamics.

For arbitrary holes the common weak limit criterion is product structure of every joint endpoint cluster law with the same terminal factor, for smooth preparations with leading access. For the constructed class, survival is of order $n^{k-1}\lambda^n$ and the criterion is exactly rank one of the disk-pair matrices concatenated over period classes. Two identical chaotic components in parallel retain memory, one directed connection gives a common leading law, and one communicating but periodic component can oscillate.

None for this problem. The protected small-disk geometry is adapted from [PC-14355, issue 9612](https://github.com/OpenRSI-Foundation/physics-commons/issues/9612). The added ingredients are the free-end collision-volume calculation, the weighted component chains and the disk observation theorem.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008825/) · [Proof and sources](proof.md) · [Internal review](review.md).

The claim concerns sufficient dynamical and opening conditions plus a criterion for memory. Access means nonvanishing relative leading survival and is characterized by visible entrance arcs in the example class. The disk-pair reduction is not asserted for every geometry or for subleading preparations.

Run python3 -I -B check.py in this folder for the [finite checks](check.py) with the Python 3 standard library. Compare with [checks.txt](checks.txt). The problem has no official checking program.

[Work log](log.md) · [Selected technical events](trace.jsonl) · [File checksums](SHA256SUMS).

Denis Titov, independent researcher. OpenAI Codex assisted with derivation, drafting and internal checks. Expert review is requested.
