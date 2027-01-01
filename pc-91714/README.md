# PC-91714 · A convex trapezoid disproves Laugesen’s second Robin eigenvalue concavity conjecture

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

After an affine shift, a thin taper produces a linear interval potential. Its coupling to the Neumann constant mode dominates the sum over higher modes. Two min–max bounds give an explicit error on the actual two-dimensional domain. The final parameters occur in (1) of the proof.

## Reproduction

Run `python3 -B check.py` here with assertions enabled and Python 3.10 or newer. The standard-library rational checks reproduce the perturbation, form comparison and strict midpoint margins in §§1–3. They also check the scaling of the two short sides. The proof supplies the form identities and min–max estimates.

## Scope and provenance

One admissible planar counterexample answers the universal yes/no question in full. The extremely small thickness is part of the mathematical construction. The proof does not require a numerical eigensolver.

[Xiaotian Li, problem proposal #17975](https://github.com/OpenRSI-Foundation/physics-commons/issues/17975) · [Laugesen, Conjecture C](https://arxiv.org/pdf/1905.07658#page=7) · [Oberwolfach report 36/2023, p. 2099](https://publications.mfo.de/bitstream/handle/mfo/4070/OWR_2023_36.pdf?isAllowed=y&sequence=4#page=83) · [Ognibene, Theorem 1.1](https://arxiv.org/abs/2407.19505) · [Dai and Sun on the ratio question](https://arxiv.org/abs/2609.23544)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
