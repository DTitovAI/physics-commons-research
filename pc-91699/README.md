# PC-91699 · An unbounded vacant path at positive intensity on Poisson streets with exponential disk radii

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Section 2 separates the two costs of a crowded strip. Sections 3–4 handle transverse crossings and cuts around large disks without a radius cutoff. Section 5 derives the joint law of the contracted grid. Section 6 extends the radius law.

## Reproduction

Run `python3 -B check.py` with Python 3.9 or newer and assertions enabled. The standard-library script checks the two series majorants, the numerical thresholds, geometric convolution coefficients and finite examples of the grid geometry. The proof supplies the probability and infinite-volume arguments.

## Scope and provenance

The explicit lower bound is intentionally conservative. This answers the positivity question. The value of the critical intensity and the case of general heavy-tailed radii are outside the claim.

[Xiaotian Li, problem proposal #17957](https://github.com/OpenRSI-Foundation/physics-commons/issues/17957) · [Hilário, Sá, Sanchis and Teixeira, Theorem 1.1 and §§2, 9](https://doi.org/10.1007/s00440-026-01470-4) · [Spinka, Lemma 2.1](https://arxiv.org/abs/2506.04797) · [Jahnel, Jhawar and Vu, §§2–3](https://arxiv.org/abs/2205.15366)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
