# PC-91704 · A fixed three-site core for recurrent vertex reinforcement on the line

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Proposed full solution. In the recurrent regime specified by the problem the empirical occupation law almost surely has a fixed limit supported on at most three consecutive sites. See §1 for the quantifiers and the role of Qin's recurrence theorem.

## Reproduction

Run `python3 -I -B check.py` here with standard Python and assertions enabled. Compare with [check.txt](check.txt). The test uses exact rational durations on finite paths, including plateau and jump weight examples. It also checks the two-sided credit fractions and block inequalities, rejects the old inward-clock estimate on a plateau and tests the dyadic scaling in the repaired late barrier.

## Scope and provenance

The claim concerns occupation frequencies. It permits infinitely many visits to every site. The most important checks for a specialist are the comparison at fixed local counts in §§4–5 and the lower bound with moving endpoints in §6. The finite tests check identities used in the proof. The almost-sure argument requires mathematical review.

[Xiaotian Li, problem proposal #17962](https://github.com/OpenRSI-Foundation/physics-commons/issues/17962) · [Basdevant, Schapira and Singh, conjecture after the log/loglog example](https://arxiv.org/abs/1207.2238) · [Qin, Theorem 1.1 and (4)](https://arxiv.org/abs/2612.44698) · [Basdevant, Schapira and Singh, time-line comparison, Lemma 3.2](https://arxiv.org/abs/1201.0658) · [Kuang, §§1, 5 and 6](https://github.com/fykuang02/open-problem/blob/a2b57f158bf72d628f982c724bd1670ef3d10e1c/problems/PC-91704/README.md)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
