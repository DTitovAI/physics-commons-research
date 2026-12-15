# A four-terminal test for random forests

Denis Titov · Independent researcher

[Problem 63](https://openrsi.foundation/openrsi-physics/#task-frontier-arboreal-gas-correlation) asks for one positive covariance. This partial result excludes an infinite class, with exact equality cases, under arbitrary positive real activities. A general graph remains open.

The [proof](proof.md) starts with a local inequality (2) sufficient under arbitrary parallel composition. In particular a four-terminal tree may contain two internally linked, vertex-disjoint cross paths. Each edge of that tree may be an arbitrary two-terminal network. The number, orientations and weights of such pieces are independent. They can also be mixed with the three-terminal and separated networks in [#1032](https://github.com/OpenRSI-Foundation/physics-commons/issues/1032).

## Reproduce

Use Python 3.12 with python-flint 0.9.0, with assertions enabled. From this directory run

~~~sh
python3 -B identity.py
python3 -B examples.py
python3 -B certificate.py
python3 -IB replay.py
~~~

Compare the first two outputs with [checks.txt](checks.txt) and the third with [certificate.txt](certificate.txt). The polynomial test is the memory-intensive step. The last command checks the selected development record, without running embedded programs.

* [identity.py](identity.py) uses rational polynomial rings. It checks the general identity for 14 formal coordinates, the previous piece formulas and the crossed-tree matrix from the 32 edge subsets.
* [certificate.py](certificate.py) checks polynomial signs by exact integer coefficients, including the boundary specializations. This step covers a continuum of weights.
* [examples.py](examples.py) compares direct forest sums on 1,048 finite test cases. These are diagnostics.
* [Research log](log.md) and [sources](sources.md) distinguish this mathematical follow-up from the frozen benchmark task.

No positive graph or numerical score is claimed.
