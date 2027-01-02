# PC-91305 · A prediction lower bound of order n^(-3/4) rules out the proposed self-consistent energy rate

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Section 1 gives the uniform quadratic energy remainder. Section 2 separates the baseline and target geometries by an elliptic response to remote perturbations. Sections 3 and 4 derive the statistical lower bound for the whole mixture. The proof works in the model on the card.

## Reproduction

Run `python3 -B check.py` here and compare with [check.txt](check.txt). The standard library suffices. Exact rational inequalities check margins, a jet minor and rate arithmetic. The test does not verify the analytic lemmas.

## Scope and provenance

The answer uses the exact LF-only covariance assumption and the factor-of-two slack. It does not determine the optimal rate or address a hypothesis of uniform covariance at all self-consistent discrepancies.

[Xiao Huang, problem proposal #11288](https://github.com/OpenRSI-Foundation/physics-commons/issues/11288) · [Yue Ma, section 1 of the pinned proof](https://github.com/yuema137/physics-commons-tasks/blob/05e138c605642a03e1e43e07b66963b9496de672/results/pc-091305-pc-91305/dft-cap.md) · [Earlier result #13336](https://github.com/OpenRSI-Foundation/physics-commons/issues/13336)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
