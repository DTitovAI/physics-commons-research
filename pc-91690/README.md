# PC-91690 · Every colour has an almost sure velocity for partially asymmetric exclusion at a sign-changing wall

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The proof compares the maximal source with a stationary finite chain and a full-line step. The expected total excess bounds all local counts at once. This permits a centre selected by the past. Only one side of a speed test is needed, including when a colour returns to the wall. Section 4 covers every time and all colours. The proof checks the rate change for step concentration and uses the two scans with their original orientation.

## Reproduction

Run `python3 -B check.py` with Python 3.9 or later and compare stdout to [check.txt](check.txt). The program uses only the standard library. For each of three rational reverse rates it checks every state in lengths 1–7, the kernel on 288 triples and the scan tail on all 2,187 seven-step discrepancy paths. It also tests the reflection formula and the powers in the final block argument.

## Scope and provenance

The claim concerns existence at the one-way sign-changing boundary of the question. The joint speed law and local equilibrium remain separate questions. The proof uses the cited full-line results, in particular the exact formula in the second version of the Bufetov–Dordzhiev preprint. The finite checks support individual identities. The almost sure conclusion is analytic and awaits expert review.

[Xiaotian Li, problem proposal #15766](https://github.com/OpenRSI-Foundation/physics-commons/issues/15766) · [Shmalo, §7 question 3](https://doi.org/10.5281/zenodo.25695099) · [Bufetov and Tian, §1.4](https://arxiv.org/abs/2610.34530v1) · [Aggarwal, Corwin and Ghosal, Proposition B.2](https://arxiv.org/abs/2204.05395v1) · [Bufetov and Dordzhiev, Theorem 1.2 and Corollary 4.4](https://arxiv.org/abs/2611.23191v2) · [Blythe and Evans, §5](https://arxiv.org/abs/0706.1678v1)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
