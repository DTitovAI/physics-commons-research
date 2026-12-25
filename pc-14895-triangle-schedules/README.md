# Joint inclusion in the original random triangle removal process

[Physics Commons PC-14895](https://openrsi.foundation/openrsi-physics/commons/p/PC-014895/) asks for a single high-probability event on which the specified random packing has spread $O(1/n)$ for all family sizes. Our proposed proof gives $(C/n^3)^k$ for any injection of the triangles into prescribed times, hence $(C/n)^k$ after summing over times. The process chooses uniformly among all available triangles throughout.

[Proof and sources](proof.md) · [Internal review](review.md) · [Technical log](log.md) · [Exact local checks](check.py) · [Output](checks.txt)

The formulation is [M. Sawhney, Problem 6, Oberwolfach Report 22/2022, PDF page 62](https://ems.press/content/serial-article-files/46961?nt=1#page=62). Section 6 of the proof distinguishes the claim from spread bounds for modified processes and constructions of complete designs. No statement at the terminal time is claimed.

Run `python3 -I -B check.py` in this directory with standard Python 3.9+ and assertions enabled. The task specifies mathematical review. The finite checks audit combinatorial terms in the argument.

Codex assisted in research, proof development and testing. The [selected technical records](trace.jsonl) omit some commands and intermediate work. Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
