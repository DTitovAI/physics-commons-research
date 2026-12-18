# When can a local experiment recover branch interference?

Denis Titov · Independent researcher

[PC-13254](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13254) · [Proof](proof.md) · [Sources and internal review](review.md) · [Work log](log.md) · [Selected technical record](trace.jsonl)

**Proposed full answer for specified local resources, submitted for independent review.** For two known pure branches with a perfectly distinguishing label, the maximum accessible interference is exactly a reflected count affinity divided by two at equal weights. The decisive count is the number $m$ of records left outside the detector's backward cone. Under $k$-wise independent bit errors at fixed $k\ge2$, the optimal signal is of order $m^{-\lfloor k/2\rfloor/2}$ with an explicit coefficient. The best sample cost for fixed advantage is of order $m^{\lfloor k/2\rfloor}$.

Independent record **readings** can coexist with a phase flag and a much smaller sample cost than independent product states. We also give a finite pairwise formula, an approximate-marginal threshold, a sharp gate criterion for prescribed Clifford evolution of perfect records, and a continuous-time locality bound. The resource model counts terminal readout sites. The matching statements have explicit quantifiers over states and circuits. They do not prescribe a single intrinsic time for every closed quantum system.

## Reproduction

* Run `python3 check.py` from this directory with Python 3.12 and NumPy. See [code](check.py) and [output](checks.txt). Floating-point checks use tolerances. No hardware or network is needed.
* With Lean 4.35.0 and matching Mathlib run `lake env lean Bounds.lean`. [Lemmas](Bounds.lean) and [local report](lean-report.txt) address auxiliary steps. The main result is a written proof.
* Use `shasum -a 256 -c SHA256SUMS` to verify file integrity. The checksums omit the manifest itself.

OpenAI Codex assisted with the development, literature comparison, writing and tests. The linked research record is a selected technical export. No independent review or project grade is claimed.
