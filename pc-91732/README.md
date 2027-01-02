# PC-91732 · Sharp order of the extremal median including both logarithmic factors

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Sections 2–4 give a uniform upper bound for simple graphs. Sections 5–7 construct admissible graphs for every sufficiently large order. Both estimates keep the same powers of n, log n and log log n.

## Reproduction

Use Python 3 with assertions enabled and run `python3 -I -B check.py` in this directory. The [reference output](check.txt) covers all five-vertex walk counts through length eight, tangent inequalities, tilted first-hit probabilities and a finite example of a mixing layer pair.

## Scope and provenance

Proposed full solution for the fixed constants and lower median on the card. The checks most worth scrutinizing are the strict deficit in §3, degree factors in §4 and the charge for repeated labels in §7. The finite computations are diagnostics. The proof is asymptotic and does not give an optimal leading constant.

[Xiaotian Li, problem proposal #17980](https://github.com/OpenRSI-Foundation/physics-commons/issues/17980) · [Christoph, Morawski and Wigderson, Question 5.2](https://arxiv.org/abs/2608.19145) · [Shmalo, Theorems 1.1 and 1.4](https://raw.githubusercontent.com/yspennstate/near-regular-percolation-components/7e523f9bf492c2ad155d8b9f847a5b2f770c6dcf/paper/main.tex)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
