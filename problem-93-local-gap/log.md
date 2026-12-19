# Development record

19 December 2026, UTC. The selected technical file record is [trace.jsonl](trace.jsonl). Timestamps of technical notes mark their recording, not necessarily the first calculation.

* 20:28–20:36. Wrote the conditioned polynomial and tested output directions annihilating the helper block. A preliminary statement about two nonzero coordinates in the zero-permanent branch was unsupported. That approach was dropped. None of the null-space reductions in these early notes is needed by the submitted proof.
* 20:36–20:37. Searched real cores with two idle rails, orthonormal columns after appending zero to two unused output rows, and variable scalar idle transmissions. Ran the commands below. The first batch had no accepted nontrivial numerical candidate. The next three batches had 12, 19 and 17 under the script's residual cut. The best probabilities were all within numerical error of 2/27. The nominal 0.07407407407407453 is a roundoff-level discrepancy and gives no improvement. See [run outputs](optimization.txt). Initial states and tolerance are in [search.py](search.py).
* 20:37–20:39. Recovered the radicals and used the core derivative test in [diagnose.py](diagnose.py). The real skew and imaginary symmetric core ranks were six and five. A positive normal left an extra flat variation beyond phases. A preliminary second-variation diagnostic needed a factor of two in the conversion from Taylor coefficient to second derivative. Computing the full active two-photon matrix identified a second eigenvector. Rotating the two modes exposed a circle at exactly the baseline. The full calculation split the normal into the three coefficients of the double-angle expression.
* 20:40–20:42. Checked radicals and minors by exact arithmetic. The official evaluator matched the baseline. Fixed the main proof and its finite checks before the administrative comparison against issue descriptions. Consulted the Knill abstract for background and, separately, the pre-cutoff numerical study cited in the README for context.
* 20:44–20:46. Directly computed the full unitary tangent ranks and quadratic coefficient on 65 angles. Extended the argument to any fixed spectator count. Corrected a normalization in the additional Fourier test and preserved the negative control. The exact certificate and official output were unchanged. Reran the tests including the external checker. [Audit](checks.md).

```sh
python3 -B search.py 4 0 26 312
python3 -B search.py 5 0 80 103
python3 -B search.py 5 1 65 794
python3 -B search.py 5 2 40 504
python3 -B diagnose.py
python3 -B exact.py --write
python3 -B stress.py
python3 -B exchange.py
```

The technical record contains selected dated research observations, generated mathematical and software files and rerun commands with output. Earlier provisional statements and an intentionally retained failed test version are superseded by the final files. It is not a full session export. It omits some exploratory scripts, intermediate edits, source retrievals and command output. Machine-specific paths were excluded and the external checker command name was standardized. No gated task package is distributed.
