# PC-91701 · The square-root block saving for fermionic maximal-mixing tests, including independent resets

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The answer is yes for every block cap from one to the number of modes. Section 2 proves the score bound by a Casimir trace. Sections 3–5 give a uniform finite-sample test for the original problem. Section 6 proves the additional reset estimate. All lower bounds and the measurement itself are credited to Rubin in the proof.

## Reproduction

Run `python3 -B check.py` with Python 3.9 or newer, NumPy installed and assertions enabled. The script checks exact scalar inequalities, dimensions and representation moments. Its floating-point calculation separately evaluates joint measurement laws on four modes. These diagnostics supplement the general proof.

## Scope and provenance

The theorem is about the number of copies. It allows arbitrary block measurements and makes no polynomial gate count claim. The additional noise result uses independent replacement by the maximally mixed state. It does not cover general memory noise.

[Xiaotian Li, problem proposal #17959](https://github.com/OpenRSI-Foundation/physics-commons/issues/17959) · [Rubin, Conjecture 7.1, §3 and Appendix I](https://arxiv.org/abs/2612.19191v2) · [Rubin, Section 3, equation (2)](https://arxiv.org/abs/2611.07271v2) · [Rubin, Proposition 2.4 and Section 10](https://arxiv.org/abs/2611.13428v4)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
