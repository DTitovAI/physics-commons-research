# PC-6890 · Precision of odd velocity powers

Denis Titov · Independent researcher

Proposed full negative answer to the [universal question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6890) based on [Fischer, Chun and Seifert, Eq. (32)](https://arxiv.org/abs/1912.01469). At friction 0.001 the current $-v^3\cos x$ in potential $\cos x$ has weak-drive uncertainty ratio at most $12913/12769<11/9$. A second argument gives violations for **constant weight** for every odd power from three onward, taking sufficiently small positive friction and then drive. The ordinary displacement question remains open here.

[Proof](proof.md) · [Literature and internal challenges](review.md) · [Work log](log.md)

Sections 1–3 suffice for the counterexample. Sections 4–5 give the constant-weight extension by a variational projection on invariant functions. The computations below check the algebra and illustrate the limiting integral only.

## Reproduction

From this directory with Python 3 run `python3 -IB check.py` and compare with [checks.txt](checks.txt). The [script](check.py) has no network dependency. With the Lean and Mathlib environment active run `lake env lean Bounds.lean`. The [source](Bounds.lean) and [report](lean-report.txt) concern scalar lemmas. The full mathematical argument is written and requires independent review. There is no problem-specific checking program listed on the card.

[Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS)

The UTC record includes public-source checks, selected mathematical checkpoints, draft file contents as written, verification commands and outputs. Some search topics and steps are summarized at review time. It is a selection of technical actions. Use the final files for the claims. Codex assisted with research, proof development, computations and drafting.
