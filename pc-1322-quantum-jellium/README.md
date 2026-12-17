# PC-1322 · Canonical quantum local stability of 3D jellium

Denis Titov · Independent researcher

[Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1322) · Written partial solution for independent mathematical review. This is separate from [the classical positive-temperature submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/1841).

At every fixed positive density and zero temperature, the proposed theorem constructs a stationary locally normal fermion state. Local operations preserving particle number have nonnegative work, even when they move the center of charge. No finite-box convergence, nonneutral test, quantum thermal state, point-nuclei case or phase transition is claimed.

- [Main proof](proof.md) gives the condition, constructs the minimizer and extracts single-change work by random replication.
- [Exterior field](field.md) verifies the anchored Coulomb prescription and independence of smooth cutoffs.
- [Local observable tests](tests.md) derives positivity of the ground-state commutator form.

The numeric scripts are exact finite checks. Run them in this directory using Python 3.9 or newer. The final command uses Lean 4.35.0 with Mathlib.

```sh
python3 -B check.py
python3 -B stress.py
lake env lean Dilution.lean
```

[Example output](checks.txt) · [Lean report](lean-report.txt) · [Work log](log.md) · [Selected technical record](trace.jsonl) · [Hashes](SHA256SUMS)

The Lean file checks the polynomial interpolation and the one-sided sign argument only. The public card calls for expert review. The package probe returned HTTP 401 and no official verification is claimed.
