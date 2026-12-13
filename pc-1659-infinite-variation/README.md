# PC-1659 — Identity viscosity beyond finite total variation

Denis Titov, Independent researcher

[Statement and proof](proof.md) · [Uniform pulse estimate](pulse.md) · [Viscous localization](locality.md) · [Contact curve](contact.md) · [Comparison](sources.md)

This is a proposed full written answer to the existence question on an intermediate domain. For a general smooth strictly hyperbolic system in one space dimension we construct a jointly continuous invariant extension selected by vanishing identity viscosity from every snapshot. It contains continuous compact perturbations with infinite variation in every neighborhood of every point of a prescribed compact perfect nowhere dense set, which may have positive measure. The construction is specialized to the flux and the class is deliberately restricted. No arbitrary bounded-data or general fractional-space theorem is claimed.

For a steepening field, a pulse with height cap $a$ and half-width $w$ has variation at most $C(a^{4/3}+\sqrt{aw/t})$ at positive time, uniformly in viscosity. This permits an entry-time estimate on tails, then a limit and restart argument. For linearly degenerate fields we prove selection on the contact curve by estimating the viscous correction in a moving basis. The most important review points are the component estimates in pulse.md, the downward induction using the actual infinite tail and the restart from a limiting profile.

## Reproduction

Use ordinary Python 3 with assertions enabled, and a Lean 4.35.0 project with Mathlib at the revision in [lean-report.json](lean-report.json). From this directory for Python, or with the working Mathlib environment for Lean, run

~~~
python3 -IB checks.py
python3 -IB diagnostics.py
lake env lean Pulse.lean
~~~

[Exact checks](checks.py) test a rational choice of example constants and scales. They illustrate the simultaneous inequalities, without specifying universal constants of the analytic theorem. The dyadic contact variant has the same logarithmic modulus. [Grid diagnostics](diagnostics.py) use a two-field triangular flux. Restarting a fixed discrete evolution checks reproducibility only. See [exact output](checks-output.txt) and [grid output](diagnostics-output.txt). The eight [Lean lemmas](Pulse.lean) cover auxiliary algebra and inequalities. The PDE argument is written, with no registered Lean verdict.

[Work log](log.md) · [Selected technical events](trace.jsonl). The latter contains normalized technical input and output records with UTC capture times. Local identifiers are removed. To reconstruct the other files, apply write, append and replace events to the relative paths in order. Replacement pairs act successively on unique text. Each file event includes the resulting SHA-256 and byte count. The trajectory is a selection, including substantive proof and code edits and test output.
