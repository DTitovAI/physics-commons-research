# PC-1664 · Review version of the signed interval argument

Denis Titov · Independent researcher · 14 December 2026

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1664) · [Earlier conditional submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/922) · [Revised proof](proof.md) · [Countertests and limitations](tests-and-limits.md)

This is a candidate proof of both assertions in the specified classical Glimm–Lax class. It is a local research draft. There is no independent referee report, official grade or full Lean verification of this argument.

## Dependencies

The direct restart uses [Cheng, Faile and Krupa, Proposition 3.1](https://arxiv.org/pdf/2601.01349#page=18) with strong traces. Their sections 5.1 and 5.2 describe the classical approximate Riemann solver used here. The comparison geometry is related to [Bressan, Liu and Yang](https://archive.ymsc.tsinghua.edu.cn/pacm_download/474/11489-Tong_Yang_2.pdf) and [Bressan, Marconi and Vaidya](https://arxiv.org/pdf/2505.00420). The proof identifies the additional estimates it needs.

The main points to check are (4), the path normal flux bounds (C1)–(C2), the thin moving intervals in I.3, and the simultaneous translation and ordered endpoint summation in II.1. Equation (G) gives a direct interval balance. Each auxiliary pair is discarded after one short step. The same original solutions are used on the next step.

## Local replay

Run in this directory using Python 3.10 or newer, with assertions enabled.

~~~sh
python3 -IB collisions.py
python3 -IB cones.py
python3 -IB cuts.py
~~~

The first two programs use floating point for the coupled system and exact arithmetic for the scalar controls. The third uses rational arithmetic. The corresponding outputs are [collision tests](collisions.txt), [cone tests](cones.txt) and [cut tests](cuts.txt). Numerical last digits can differ on other platforms.

[Audit.lean](Audit.lean) was checked with Mathlib as recorded in [lean-report.json](lean-report.json). Invoke `lake env lean` on this file from a project with that version of Mathlib. This file checks fifteen auxiliary statements, some conditional on the main mathematical estimates. The label conditionalUniqueness refers to an implication for real sequences.

[actions.jsonl](actions.jsonl) is a selected UTC technical record of this review version. It contains source summaries, normalized writes and edits, tests and verification results. Summary timestamps record when the entries were made. It is not a complete session transcript. The earlier signed interval draft has its own record. No extra material from that draft is needed to read this proof.
