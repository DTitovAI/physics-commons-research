# PC-2239 · Measuring a disordered point-gap index with paired pulses at one cut, with a calibration converse

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002239/) · [Proof](proof.md) · [Internal review](review.md)

For passive finite-range one-dimensional linear lattices with a uniform point gap, give a protected response, quantitative conditions on the apparatus and obstructions for other readouts. The full solution claim refers to the specified-class criterion in the question. Phase-sensitive detection and a reference are required.

Let $P$ select the right half, $F=(e^{izt}e^{-itH}-I)/(-it)$ and use paired launches $x,Px$. Write $y=Fx$, $d=Py-FPx$. In a window $W$ measure $S_W$ and $C_W$, the compressions of the second moments of $yy^\dagger$ and $dy^\dagger$. Then $\operatorname{Re}\operatorname{Tr}(C_W S_W^{-1})$ converges exponentially in window radius to $-\operatorname{ind}(P(H-zI)P)$ on the half-line. The theorem allows unknown correlated input covariance bounded above and below. Explicit time, buffer, sample and error estimates suffice for rounding with resources independent of total length at fixed margins. For strictly passive devices, only scalar bounded linear counters on the complex relative matrix have locally constant real readout under the full finite-interval perturbation class of Section 5.

The response factor $[P,F]F^{-1}$ is localized at the cut even for nonlocal drive covariance. This controls compression before inversion. The trace formula and a short-time homotopy identify the index. Two variations of the filter establish the converse.

[Qian, #2992](https://github.com/OpenRSI-Foundation/physics-commons/issues/2992) obtains a cut index and converse for integrated losses in a fixed chiral input and drain model with a singular-value margin. With a different observable we treat general point-gapped passive linear chains, including disorder, without requiring that block structure, a uniform drain rate or an open-chain inverse.

[Bergholtz et al.](https://arxiv.org/abs/1912.10048) · [Li et al.](https://arxiv.org/abs/2012.08799) · [Claes and Hughes](https://arxiv.org/abs/2007.03738) · [Gross et al.](https://arxiv.org/abs/0910.3675) · [Rudner and Levitov](https://arxiv.org/abs/0807.2048) · [Rakovszky et al.](https://arxiv.org/abs/1611.09670) · [Okuma and Sato](https://arxiv.org/abs/2205.10379) · [Wu et al.](https://arxiv.org/abs/2611.23989) · [Jiang et al.](https://arxiv.org/abs/2609.07228)

## Reproduction

Run in this directory using Python 3 and NumPy (tested with version 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script covers signed shifts with singular open filters, disorder, correlated inputs, a half-drive variant, Gaussian samples, a numerical error budget and controls for one-port readout and broken pairing.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
