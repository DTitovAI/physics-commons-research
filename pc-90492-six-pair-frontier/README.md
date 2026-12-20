# Optimal six-pair acceptance over a continuum of input fidelities

Read [the new continuum result](continuum.md) first. [Issue 4287](https://github.com/OpenRSI-Foundation/physics-commons/issues/4287) already reports the exact fixed input result. Here the entire boundary is certified for input fidelity at least 13/16 and the 99 percent target is settled at all inputs.

Run **python3 -B curve.py** here, with Python 3.9 or later and a C++17 compiler named **c++**. [The driver](curve.py) rebuilds and replays the generating trees, uses [the decision graph](interval.cpp) to certify 642 polynomial coefficients and the algebraic transition, and writes the [expected output](curve.txt) to standard output. The integer polynomial table lists coefficients in ascending powers. To print all tree rows directly, compile **frontier.cpp** and run its executable with argument **all** or **high**. No network or external library is needed.

## Fixed input as a cross-check

For [PC-90492](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90492), the optimum in the specified randomized adaptive bilateral Clifford class is **74214119408 / 78750984375** at accepted fidelity **99/100**.

- [Derivation and use of the tree file](proof.md), including a scalar upper certificate in Section 4.
- [All upper vertices and both tree tables](policies.txt). Each leaf row includes four integer Bell counts, even if the leaf aborts.
- [Upper hull search](frontier.cpp), [direct support search](dual.cpp) and [independent word routing](check.py).
- [Scope and comparison](review.md), [technical log](log.md), [selected technical record](trace.jsonl), [output](checks.txt) and [hashes](SHA256SUMS).

Run **python3 check.py** here with Python 3.9 or later and a C++17 compiler named **c++**. No third-party Python packages are required. Leave assertions enabled. The two programs build in temporary directories. The script checks the complete search output against the saved table and verifies every leaf, the supporting line, both mixture weights and saturation of the target. The proof is computer assisted.
