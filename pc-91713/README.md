# PC-91713 · Unbounded permutation gain with pure assistance and a sharp supremum for K distinct Schmidt weights

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The resource coherently combines one maximally entangled block per level. The channel has many sectors of each size. In §§3–4 the possible loss from reference pinching is bounded by a conditional entropy, and the dimension mismatch pays for both conditional entropies. Section 5 checks sharpness and rank dependence.

## Reproduction

Run `python3 -B check.py` with assertions enabled and NumPy installed. The recorded run used NumPy 2.5.5. The test uses a fixed seed, finite-dimensional channels built from isometries, and integer checks of the sector identity. The general estimates are analytical.

## Scope and provenance

All dimensions are finite for every example and grow along the sequence. The two objectives are optimized separately. The fixed-K result concerns a supremum. It does not assert attainment at a single finite dimension or for every fixed state.

[Xiaotian Li, problem proposal #17974](https://github.com/OpenRSI-Foundation/physics-commons/issues/17974) · [Wang, Proposition 2, §6.2, Appendix C.4 and §8](https://arxiv.org/abs/2612.34512) · [Wang and Hayashi on the communication setting](https://arxiv.org/abs/2001.01845)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
