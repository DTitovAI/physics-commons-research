# PC-1661 · Interacting waves in the strictly upwind regime

Denis Titov · Independent researcher · 20 December 2026 UTC

Proposed partial solution. For the triangular flux $(f(u),av+g(u))$ with separated interior speeds, a genuinely nonlinear scalar field near the reference state and a constant contact, the [proof](proof.md) gives a local strong error $O(\sqrt h(1+|\log h|))$ for arbitrary sufficiently small BV data. The [comparison](review.md) distinguishes this from the earlier speed-one obstruction and records limitations.

With Python 3.9 or later, assertions enabled, run these [finite tests](check.py) in this directory.

    python3 -B check.py

Compare to [checks.txt](checks.txt). With the Lean and Mathlib versions in the [build record](lean-report.json), from the Mathlib root run the following with the absolute path of [Transport.lean](Transport.lean).

    lake env lean /absolute/path/to/Transport.lean

The eight local lemmas cover algebraic steps including the cellwise cancellation. They do not formalize the analytic theorem. The official milestone covers general systems. There is no registered checker verdict for this partial argument.

[Log](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS). OpenAI Codex assisted with research, derivation, drafting and checks.
