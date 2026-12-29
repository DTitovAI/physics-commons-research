# PC-1532 · The asymmetric continuum Widom–Rowlinson gas

**Written partial result.** For the original two-color model with unequal positive activities, the [proof](proof.md) gives an intensity jump inequality, a sufficient condition via Poisson connections with independent holes, and activity-ratio criteria independent of the absolute activity scale. In the plane a ratio at least $23/2$ suffices. This is a sufficient ratio, not a sharp threshold. General uniqueness for all unequal pairs remains unproved here.

- [Sources and scope](sources.md) and [internal review](review.md)
- [Backward computation](check.py) and [expected output](checks.txt)
- [Forward computation](stress.py) and [expected output](stress_output.txt)
- [Scope of the submission](submission/README.md) and [official output](check_output.txt)
- [Development log](log.md), [selected technical events](trace.jsonl) and [file digests](SHA256SUMS)

Run the local arithmetic checks with Python 3.9 or later from this directory. No dependencies are required.

~~~sh
python3 -I -B check.py
python3 -I -B stress.py
~~~

Both computations bound a packing relaxation by integers. The probability arguments are analytic. The registered Lean checker expects the entire conjecture, and there is no claimed pass. The work is offered for mathematical review.

Denis Titov · Independent researcher. AI assistance is described in the development log.
