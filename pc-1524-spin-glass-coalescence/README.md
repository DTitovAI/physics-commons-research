# What fast coalescence would imply for an Edwards–Anderson spin glass

Denis Titov · Independent researcher · [PC-1524](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1524)

**Proposed full written answer for independent review.** In two and three dimensions consider shared random-site heat-bath updates on growing periodic boxes. Two full independent fair initial configurations suffice. If the probability of meeting within some fixed multiple of $N\log N$ updates has positive limsup, the temperature must be strictly above the pure ferromagnetic Curie point. The Gibbs state is unique with exponential decay of the averaged squared correlations. At or below that point the early meeting probability tends to zero with a near-volume exponent.

This is a one-way criterion. The physical spin-glass transition temperature and the exact temperature for loss of fast coupling are separate questions. Finite-size numerical trends can coexist with this limit.

Read the [theorem and proof](proof.md), [source comparison and attempts to falsify it](review.md), [technical log](log.md) and [selected development record](trace.jsonl). The finite checks cover paired random maps, spectral inequalities, a signed boundary expansion and clock normalization.

## Reproduction

* Run `python3 check.py` from this directory with Python 3.12 and NumPy. See [code](check.py) and [output](checks.txt). Floating-point checks use tolerances. No quantum hardware or network is needed.
* With Lean 4.35.0 and matching Mathlib run `lake env lean Bounds.lean`. [Lemmas](Bounds.lean) and [local report](lean-report.txt) address auxiliary steps. The main result is a written proof.
* Use `shasum -a 256 -c SHA256SUMS` to verify file integrity. The checksums omit the manifest itself.

OpenAI Codex assisted with the development, literature comparison, writing and tests. The linked research record is a selected technical export. No independent review or project grade is claimed.
