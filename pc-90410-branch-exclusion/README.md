# Four branch points and no others in a spectral half-plane

Partial result for [PC-90410](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90410). Every positive real gradient is covered. The spectral restriction is $\operatorname{Re}\lambda\le18.5$. The four previously located examples exhaust this range, including its nonreal part. No global exclusion is claimed.

1. [Continuum argument and theorem](proof.md)
2. [Box estimates, derivatives and coverage](enclosures.md)
3. [Scope, attribution and independent checks to request](review.md)
4. [Technical development](log.md) and [selected technical record](trace.jsonl)

## Reproduction

From this directory run **python3 -B check.py** with assertions enabled. The tested setup used Python 3.12, NumPy 2.3.5 and python-flint 0.8.0. The entry point [check.py](check.py) runs exact radial tests, the [large-gradient estimate](trap.py) and [root and exclusion tests](boxes.py). No input tables or network connections are needed. It uses up to four workers. Allow several minutes on a desktop. A traceback, unfinished job or disabled assertions is a failed verification. Expect three sector bounds, four isolated roots, 13 exhausted jobs and a final PASS as in [the recorded output](checks.txt). The finite verification depends on the analytic estimates, particularly the gap, the trap and the residual identities. It is not a formal proof checker.

The four local centers and the constrained reduction are credited to [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3539). The new part is exhaustiveness. Please check the mathematics and the code independently.
