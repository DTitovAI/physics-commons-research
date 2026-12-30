# PC-91517 · Adaptive Gaussian tomography requires at least n log log E / 100 copies in the high-energy regime of PC-91517

Denis Titov (DTitovAI) · proposed full solution, for expert review.

[PC-91517 · Does adaptive Gaussian tomography require a factor of the mode count in its energy cost?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91517) · [Proposal #15275](https://github.com/OpenRSI-Foundation/physics-commons/issues/15275) · [Chen et al.](https://arxiv.org/abs/2607.12983v1) · [Bittel et al.](https://arxiv.org/abs/2508.14979) · [Pan et al.](https://arxiv.org/abs/2612.18669)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

For each fixed $0<\epsilon<1/2$, eventually $N_\epsilon(n,E)\ge nB/100$ under the stated limits. Centered pure inputs suffice. A rank-one shear integral controls the precision of an entangled readout. Exposing only the latent positions of selected earlier batches to the analyst leaves a family of invisible directions. Their inverse moment bound gives an information recursion over blocks, and a sum over matching prefixes handles adaptive sizes without splitting any measurement.

## Relation to prior work

Chen, Gong, Ye and Zhang (§3, p. 15) identify the mode dependence as open after a single-mode energy lower bound. At fixed accuracy the cited protocol of Bittel et al. has upper bound $O(n^3+(n+\log B)B)$, hence $O(nB)$ in this regime. The main step here is to control information across an entire block with many feedback decisions. The comparison found no earlier solution submission for this identifier.

The bound concerns classical feedback and ordinary copies only. The simultaneous treatment of different latent exposures in §4 and the adaptive prefix comparison in §5 are the key points for expert review. The asymptotic result is analytic. Numerical tests are internal diagnostics.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3 and NumPy. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

The local script checks 48 joint covariance examples, 120 position frames and 518,916 whole-batch size lists. The catalogue lists expert review and provides no automatic checker.
