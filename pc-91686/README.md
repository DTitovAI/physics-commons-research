# PC-91686 · The Poisson fixation threshold equals the single-source density, with a direct proof for general loads

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The result addresses the comparison in the statement of PC-91686. Sections 1–3 set the flux convention and prove fixation below the threshold. Sections 4–6 give a simultaneous obstruction to stabilization above it. The load hypotheses differ on the two sides. The i.i.d. Poisson case meets both.

## Reproduction

Run `python3 -B check.py` from this directory using Python 3.9 or later with the standard library. Compare stdout with [check.txt](check.txt). The program checks the conservation identity, splicing with tied coordinates, overshoot probabilities, the variance bound and scale inequalities.

## Scope and provenance

The contribution beyond the implication of [#5247](https://github.com/OpenRSI-Foundation/physics-commons/issues/5247) and Shmalo is a direct spatial proof and an extension to non-Poisson initial laws. I claim no priority for the indirect implication. The question excludes the behavior at $\mu=\mu_c$. Finite tests check identities and inequalities used in the proof. They do not simulate or certify infinite-volume fixation.

[Xiaotian Li, problem proposal #15741](https://github.com/OpenRSI-Foundation/physics-commons/issues/15741) · [Shmalo, Theorems 1 and 8 and open question 1](https://doi.org/10.5281/zenodo.25388427) · [Campailla et al., Conjectures 5.5 and 5.6](https://arxiv.org/abs/2612.07571) · [Fixation input](https://arxiv.org/abs/2410.18905v2) · [Shmalo, interval mixing](https://doi.org/10.5281/zenodo.25389291) · [Hoffman et al., related model](https://arxiv.org/abs/2406.01731) · [Titov, PC-90608, fixed version](https://github.com/DTitovAI/physics-commons-research/blob/8e1b9a7b079f72ca91e88c85dc8a75027201a2d7/pc-90608-sandpile-cutoff/proof.md) · [fykuang02, PC-90608](https://github.com/fykuang02/PC-90608/blob/v1/README.md)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
