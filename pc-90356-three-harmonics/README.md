# PC-90356 · Three arbitrary harmonics

The triangle bound holds at every test radius for at most three nonzero Taylor coefficients, with arbitrary degrees and phases. The proof combines a published contact lemma with a radial zero test and a lattice covering. The unrestricted spectrum is open in this work.

Read [proof.md](proof.md), [certificate.md](certificate.md) and [the source comparison](review.md). Run the primary check using Python 3.9 or later and a C++17 compiler with signed 128-bit integers.

~~~sh
python3 -B check.py
~~~

Compare with [checks.txt](checks.txt). An optional second pass uses python-flint 0.8.0 and the same compiler.

~~~sh
python3 -B audit.py
~~~

The integer verifier is part of this proof. It is a local verifier written for this result. There is no official task program.
