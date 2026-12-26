# PC-9655 · Composition with settings chosen in advance

**Proposed partial result.** A joint quantum measure at every copy number forces a strongly positive one-copy measure if one side has two binary settings. The other side may have any finite settings and outcomes. This answers the non-branching CHSH question in the final section of the [Multi-DAC paper](https://github.com/Multi-DAC/releases/blob/8c7a65fba47992220ea080fafb9787f2c98363a9/quant-ph/all-copies-jqm-chsh/documentation/paper.tex).

For general finite experiments a separating positive tensor, auxiliary copies and a parity selection give an exact alternative. A behaviour outside strong positivity survives all orders precisely when its product linear expectations are nonnegative on every indicator in the span of measured events at every order. Whether such a behaviour exists remains open. For any finite cutoff we construct an outside behaviour passing all tests up to that cutoff, allowing the number of settings to grow.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009655/) · [Original motivation, §4](https://arxiv.org/abs/1311.6287) · [Proof and sources](proof.md) · [Internal review](review.md) · [Work log](log.md) · [Code](check.py) · [Output](checks.txt)

Run **python3 -I -B check.py** in this folder with Python 3.9 or later, assertions enabled. This uses only the standard library and exact arithmetic. It checks examples and algebra used in the proof. The proof is analytic and the problem calls for expert review. Selected technical events in UTC appear in trace.jsonl. Personal and local environment information has been removed. SHA256SUMS covers the other seven files.
