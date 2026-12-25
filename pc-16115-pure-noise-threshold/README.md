# An exponential upper bound on the guaranteed pure fraction

[PC-16115](https://openrsi.foundation/openrsi-physics/commons/p/PC-016115/) concerns full separability of white-noise mixtures of **arbitrary** pure multiqubit states. The upper bound on the worst-case threshold is now $O(\sqrt{m\log m}\,5^{-m/2})$. The exponential rate exists and lies between $1/\sqrt6$ and $1/\sqrt5$. For every $m\ge48$ we specify by a finite sign choice a pure input whose mixture at $1/(2^m+1)$ is positive under all partial transposes and fails full separability.

We submit this as a **partial result**. Sections 2–4 also give an exact algebraic specification for each fixed $m$ with a terminating root selection. The calculation may be extremely large. We have no simple general expression or exact asymptotic base. The sharp $\sqrt5$ growth in Section 5 concerns only product input columns under a two-sided test.

[Proof and sources](proof.md) · [Internal review](review.md) · [Technical log](log.md) · [Finite checks](check.py) · [Output](checks.txt)

Run `python3 -I -B check.py` from this folder with Python 3.9 or later and assertions enabled. The problem is designated for mathematical review. These are internal tests only.

Codex assisted with research, derivation, writing and checks. [Selected technical records](trace.jsonl) contain source metadata, selected queries, program inputs, proof snapshots, technical notes and test outputs. Some steps and intermediate edits are omitted. Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
