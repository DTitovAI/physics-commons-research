# Local equilibration by a finite interaction range test

Denis Titov · Independent researcher · [Physics Commons PC-10802](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10802)

**Partial result for the hopping and range-$b$ density interactions in (1), at most two excitations above the vacuum.** The general finite-density question remains open. The two-excitation cutoff is on the support of the entire initial state, not just its local mean. Consider periodic spin chains with exchange hopping and fixed-range pair interactions, prepared with at most two spin flips including possible coherences. An explicit interacting subclass admits a uniform bound on local mean trace distance to its own finite-volume infinite-time average. For range $b$, a duration and volume each at least $(C/\epsilon)^{4b}$ suffice. With number symmetry the power drops to $2b$. The bound covers every observation window of that duration or longer.

* [Proof](proof.md) includes the microscopic checks, uniform energy bounds and a sharp family. The lower examples may depend on the duration. No finite-density result is claimed.
* [Literature and internal review](review.md) gives comparisons and failure tests.
* [Research log](log.md) and [selected technical record](trace.jsonl) document development.

## Reproduction

* Run `python3 check.py` from this directory with Python 3.12 and NumPy. See [code](check.py) and [output](checks.txt). Floating-point checks use tolerances. No quantum hardware or network is needed.
* With Lean 4.35.0 and matching Mathlib run `lake env lean Bounds.lean`. [Lemmas](Bounds.lean) and [local report](lean-report.txt) address auxiliary steps. The main result is a written proof.
* Use `shasum -a 256 -c SHA256SUMS` to verify file integrity. The checksums omit the manifest itself.

OpenAI Codex assisted with the development, literature comparison, writing and tests. The linked research record is a selected technical export. No independent review or project grade is claimed.
