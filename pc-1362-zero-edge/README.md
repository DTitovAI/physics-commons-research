# PC-1362 · Continuous response at zero rate

[Proof](proof.md) · [Scope, prior work and internal checks](review.md) · [Technical log](log.md) · [Selected records](trace.jsonl) · [Hashes](SHA256SUMS)

Run `python3 -B check.py` with Python 3.9 or later, standard library only, assertions on. Compare [check.txt](check.txt). The interval certificate and generator checks are exact. The inverse temperatures and energy diagnostics for h = 1/2 are floating-point illustrations using bisection and midpoint integration.

[Solution.lean](submission/Solution.lean) contains only helper lemmas about the edge polynomial and cubic monotonicity. To repeat the local arithmetic check use Lean 4.35.0 with Mathlib in a matching Lake project, and run `lake env lean` on the file. The [official attempt](check_output.txt) used the unmodified scoped verifier for PC-1362 with the submission directory. The environment for that comparator was unavailable. The attached lemmas do not solve its square-lattice target.
