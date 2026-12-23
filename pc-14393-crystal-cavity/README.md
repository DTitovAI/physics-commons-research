# PC-14393 · An eight-cell dielectric in the full Maxwell cavity with exact low poles and a bound on omitted screening

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014393/) · [Proof](proof.md) · [Internal review](review.md)

Whole construction question for one specified polarizable solid. The microscopic model is a two-branch, eight-cell harmonic crystallite in a grounded perfectly conducting cube, with finite charge clouds and all Maxwell modes. No macroscopic dielectric fit is supplied.

The model has exactly ten mixed and three free electromagnetic modes below frequency 2 in the stated units. The same normalized oscillator generates both electric components, with infinitely many transverse harmonics and longitudinal polarization fraction $1/3$ in the worked symmetry sector. Static matching of the eliminated sector gives the exact test susceptibility $13/17$ and a bound $\|C\||s|/(4-|s|)$ on the pole-subtracted response error at squared frequency $|s|<4$, with optional positive oscillator completions accurate through order $2k-1$.

Decompose by cell reflections, then reconstruct the electric field from the full Maxwell resolvent. The interaction from omitted modes is the static susceptibility minus the low pole sum. A second insertion of the same screening fails the static test.

[Qingyun Qian #3078](https://github.com/OpenRSI-Foundation/physics-commons/issues/3078) gives a constrained harmonic pattern with two transverse components and a static elimination of a second polarization with an inverse-operator bound. Here all sixteen cell displacements can move, the empty field spectrum is infinite, and the reduced Hamiltonian matches the low poles and their weights exactly. The regular response has its own error estimate.

[Cavity materials](https://arxiv.org/abs/2604.08666) · [Reference dressing](https://arxiv.org/abs/2603.18933) · [Electronic screening](https://arxiv.org/abs/2610.18999) · [Longitudinal-transverse polaritons](https://arxiv.org/abs/2201.10948)

## Reproduction

Run in this directory using Python 3 and the standard library only (Python 3.9 or later).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The rational script encloses all ten bright roots with an infinite-tail bound, two weights and a strictly positive omitted part of the static response. The dark-mode count and the response bound are analytical.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
