# PC-141 · YM-E2 · Stress correlations at overlapping separations

Denis Titov (DTitovAI) · Independent researcher · Prepared with OpenAI Codex for expert review

Conditional partial result on the [trace threshold](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E2/). Starting from two correlations in one phase, we obtain a decreasing mass estimate, an exact sampling condition for a series of decay errors and a sharp bound on the later trace correlation. A fixed marker degree can conceal a gapless selected spectrum. The physical estimate needed for a positive threshold remains open.

* [Proof](proof.md) gives the assumptions and derivations. Sections 3–4 include the counterexample at the limiting scale ratio. Section 5 sharpens a bound with the same input as [Sun #7266](https://github.com/OpenRSI-Foundation/physics-commons/issues/7266), using the stress kernels of [#6421](https://github.com/OpenRSI-Foundation/physics-commons/issues/6421).
* [Review](review.md) covers the scope, comparisons, failure tests, further sources and the integer proof of the quantitative improvement at a scale ratio of two.
* [Technical log](log.md) and [selected events](trace.jsonl) describe the work. [Checksums](SHA256SUMS) cover the other seven files.

Run in this directory with Python 3.9 or later and assertions enabled.

~~~sh
python3 -I -B check.py
~~~

The [output](checks.txt) has three parts. Rational arithmetic checks the first missed marker mode. Floating point diagnostics illustrate the extremal curve and a finite truncation of the counterexample. The last integer calculation bounds both constants at twice the separation. Only the displayed interval claims use that finite certificate. No sample of the physical Wilson theory is used.

Problem source and credit · [Physics Commons](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [Yang–Mills roadmap](https://openrsi.foundation/openrsi-physics/data/yangmills.json).
