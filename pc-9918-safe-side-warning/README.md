# PC-9918 · Two-sided basin-distance warnings from interior probes with co-varying drivers

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009918/) · [Proof](proof.md) · [Internal review](review.md)

The full conditions-and-construction question for resolved multidimensional dynamics with a simple slow mode and controlled fast variables. We target geometric distance to the complement of the frozen basin, with separate reporting of recovery and explicit abstention when information is insufficient.

A pair of tilted faces and a contracting core give a finite two-sided distance certificate without a sampled saddle. For regular folds and cusp-scale approaches covered by Section 3, the distance is $h(R+o(1))/\|w\|$ with scaled first exit root $R$, state scale $h$ and normalized left slow vector $w$. A simultaneous joint-input regression enclosure yields valid warning comparisons even for singular designs when the requested rows are supported.

Fast elimination corrects the cubic. A connected segment contains a trajectory trapped outside the attracting core, giving the upper distance bound even if escaping trajectories can return. The diagnostic distinguishes recovery and distance trends and gives a separate fold-distance test for supported control directions.

[#3110](https://github.com/OpenRSI-Foundation/physics-commons/issues/3110) gives scalar fold relations, a limitation and finite brackets using coverage to the repeller or a known global form. Here a shrinking neighborhood with quantified smoothness permits entirely interior measurements, including in a multidimensional tilted basin. The synthetic parameter recovery in [#4364](https://github.com/OpenRSI-Foundation/physics-commons/issues/4364) has a different target.

[Motivating review](https://arxiv.org/abs/2511.01168) · [Gamot and Van Dooren](https://arxiv.org/abs/2606.13921) · [Sieber and Thompson](https://arxiv.org/abs/1103.3064) · [van Kan et al.](https://arxiv.org/abs/2112.03260) · [Abbasi-Yadkori, Pál and Szepesvári](https://arxiv.org/abs/1102.2670)

## Reproduction

Run in this directory using Python 3 and NumPy (tested with version 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Three rational examples test finite error bounds. One doubles recovery while halving the true safety distance. Additional computations check a rank-deficient joint design and a fast-mode correction.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
