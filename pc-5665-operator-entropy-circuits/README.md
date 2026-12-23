# PC-5665 · Exact crossing slopes and logarithmic operator entropy in a strictly local scheduled drive

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005665/) · [Proof](proof.md) · [Internal review](review.md)

Leading growth in specified local circuits with the thermodynamic limit taken first. The interacting gas is integrable by ballistic occupation transport. The other family is a nonperiodic drive with a complete set of uniformly localized transported spin integrals, exact returns at increment boundaries and a logarithmic influence cone.

For the specified gas in every $d\ge2$, $S(t)=\kappa t+O(1)$ for any fixed local operator, with $\kappa$ from a finite weighted sum of Laurent matrix ranks. The localized circuit has $S(t)=O((\log t)^d)$ for all such operators and a central flip has $S(t)=(2^{d-1}/d!)r^d+O(r^{d-1})$ bits where $36r+(2d-1)\log_2 r=\log_2 t+O(1)$. In one dimension this gives $(\log_2 t-\log_2\log_2 t)/36+O(1)$ bits counting every elementary layer.

Finite local measurements reduce the first calculation to binary crossing ranks up to a bounded error. In the second, an exact local pulse identity produces antipodal phases. Compression of unfinished words controls all intermediate times. The order of growth survives a specified disorder in target angles and clock counts.

[Qian and Yu, #4209](https://github.com/OpenRSI-Foundation/physics-commons/issues/4209) give the cubic collision mechanism, angular flip entropy, a linear upper bound and a localized example with bounded growth. Here the leading coefficient includes extensively overlapping tracks and arbitrary local operators. A separate strictly local chain realizes unbounded logarithmic growth including intermediate pulses.

[Dowling](https://arxiv.org/abs/2603.05656) · [Pineda-Jiménez et al.](https://arxiv.org/abs/2601.12446) · [Žnidarič](https://arxiv.org/abs/1803.02874) · [Tan and Prosen](https://arxiv.org/abs/2603.19363) · [Pozsgay](https://arxiv.org/abs/2609.39401) · [Further comparisons](https://arxiv.org/abs/2609.05121) · [Rule 54](https://arxiv.org/abs/1901.04521)

## Reproduction

Run in this directory using Python 3 and NumPy (tested with version 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Tests cover crossing ranks up to length 100, finite spectra, Pauli transport, pulse costs and lattice counts through dimension four.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
