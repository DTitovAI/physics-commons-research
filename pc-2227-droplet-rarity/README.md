# Rare outcomes after a deterministic spin-chain quench

A half-filled contiguous droplet in a translation-invariant density-dressed XX chain gives different rarity laws on the same energy shell. At observable accuracy $1/4$ the counting fraction is $\exp[-I(12/25)L+o(L)]$, with $I(12/25)\simeq0.2675334$. Actual diagonal weight is $\exp[-(36/625)L^2+o(L^2)]$. Both hold at all large integer lengths. A grouped effective-dimension inequality sufficient for the question holds in particular on all sufficiently large prime powers of primes at least eleven. This is a quantitative example for the public existential question. The separate, registered Ising milestone remains open in this work. [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2227). [Analytic proof and references](proof.md). [Earlier construction by Kangqiao Liu](https://github.com/OpenRSI-Foundation/physics-commons/issues/493).

From this directory, run Python 3.12 with NumPy for the numerical comparison, and standard Python for the exact integer audit.

~~~sh
python -B verify.py
python -B audit.py
~~~

[Enumeration and independent direct spin matrices](verification.json). [Exact cyclotomic checks](audit.json). For the four auxiliary inequalities, run the following in a configured Mathlib project, giving the full path to the included file. [Lean source](Quench.lean). [Local Lean version and check](lean-check.json).

~~~sh
lake env lean /path/to/Quench.lean
~~~

[Work log](log.md). [Public tool and test record](trace.jsonl).
