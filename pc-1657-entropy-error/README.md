# PC-1657 — How much can one entropy residual hide?

Denis Titov, Independent researcher

[Claims and cube-root bound](proof.md) · [Scalar proof](fan.md) · [Coupled case](transport.md) · [Credit and sources](sources.md)

This partial answer sharpens the fixed-data obstruction of Kaiwen Jin from power $3/7$ to exclusion of every proposed little-oh of the cube root, with the datum allowed to depend on the proposed modulus. A single example excludes every better power. For positive translating Burgers trains over varying data the cube-root order is sharp. For general scalar genuinely nonlinear waves and for a nonlinear density coupled to several linearly degenerate fields we give positive algebraic upper bounds under the full strip-residual assumptions. A general coupled-system upper estimate remains open here.

The key upper-bound step is to test a single entropy relative to the slope of a capped backward fan. Stopping at the first height $h$ bounds both the terminal area and the weighted squared slope of the deficit. For contacts, a mass coordinate obtained from the approximate conservation law makes it possible to remove the transported entropy contributions.

## Reproduction

Use Python 3 with assertions enabled and Lean 4.35.0 with Mathlib at the revision recorded in [lean-report.json](lean-report.json). From this directory for Python, or with the working Mathlib environment for Lean, run

~~~
python3 -IB checks.py
python3 -IB scales.py
lake env lean Chain.lean
~~~

[Exact checks](checks.py) include a nonquadratic entropy and flux, contact compatibility, pulse areas and both width regimes. [Scales](scales.py) uses exact rational powers before converting to logarithms for display. See [check output](checks-output.txt) and [scale output](scales-output.txt). The nine [Lean lemmas](Chain.lean) check algebra, including the signed relative entropy identity and terminal inequality. The main arguments are written and are not registered Lean proofs.

[Work log](log.md) · [Selected technical events](trace.jsonl). These are normalized technical records of source comparisons, calculations, file edits and test results. Local identifiers are removed. UTC timestamps refer to record capture. To reconstruct the other files, apply write, append and replace events on their relative paths in order, applying any replacement pairs successively to unique text. File events contain SHA-256 and byte counts.
