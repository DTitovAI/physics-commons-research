# Wilson transfer spectra at polynomial scales

[PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-C12](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C12/) · Partial analytical result.

Read [the theorem and setting](proof.md) first. The four sections give [bounded local probes](1-trials.md), [occupation on the coarse momentum torus](2-annuli.md), [a finite-torus action identity](3-action.md) and [the remaining asymptotic test](4-scaling.md). See [scope and source comparison](audit.md) for prior contributions, limits of the claims and attempted refutations.

For both groups the interval estimate goes down to energies of order $1/\sqrt b$. The required $F_N(b)$ is exponentially smaller. A positive lower endpoint for an occupied interval does not imply a positive gap. No pure-vacuum selection, exponential rate, continuum construction or expert confirmation is claimed.

## Local reproduction

From this directory run the following with Python 3.9 or newer and its standard library. No network or simulation data are needed.

~~~sh
python3 -I -B geometry.py
python3 -I -B cut.py
python3 -I -B moments.py
~~~

* [geometry.py](geometry.py) enumerates paths, square edges and changed links through dyadic $R=32$ and samples the two-frequency response. The geometry checks are discrete. The sine grid is a floating-point test.
* [cut.py](cut.py) tests the spatial correlation algebra and geometric sum bound with rational arithmetic, including endpoint atoms. It also integrates the centered derivative on an eight-site two-state ring with a field, comparing to the direct log ratio. The ring tests the centering and reflection algebra only.
* [moments.py](moments.py) uses exact rational nodes to test the construction matching a finite list of moments and checks the nonnegative polynomial lower bound on examples. These are abstract measures.

Compare the three JSON objects with [check_output.txt](check_output.txt) or the outputs in [trace.jsonl](trace.jsonl). File digests are in [SHA256SUMS](SHA256SUMS). [The technical log](log.md) gives the scope of the selected record. The analytical proof needs expert review. Passing the programs is only a check on the listed finite cases.
