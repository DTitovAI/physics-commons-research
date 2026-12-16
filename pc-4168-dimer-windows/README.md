# Seven infinite families of three-dimensional dimer boxes

Denis Titov · Independent researcher · [PC-4168](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4168)

**Partial result for mathematical review.** Square flips and cube trits connect every pair of tilings with cross section $3\times b$ for $3\le b\le7$ or $4\times b$ for $b=4,5$ and any length of even total volume. The diameter grows at most linearly in length. For rate one per move the relaxation time grows at most quadratically. Arbitrary cross sections are still outside the proof.

* [Proof and algorithm](proof.md) · [relaxation estimate](mixing.md)
* [C++ recurrence](window.cpp) · [all window counts](windows.txt) · [direct enumeration and runner](check.py) · [quick output](checks.txt)
* [Auxiliary Lean induction](Peel.lean) · [compiler record](lean-report.txt)
* [Log](log.md) · [technical record](trace.jsonl) · [hashes](SHA256SUMS)

## Reproduction

In this directory, with Python 3.10 or later and a C++17 compiler on the path, run

~~~sh
python3 -B check.py --full
~~~

The full command recompiles and recomputes all seven integer tables, compares every output line, and does separate whole-matching checks. Use it to verify the finite part. The quick command `python3 -B check.py` recomputes four smaller sections, checks the recorded endpoint conditions for all seven, and runs the same direct checks. On the three larger sections the quick command only reads the tables. To recompute just one section use e.g.

~~~sh
c++ -O3 -std=c++17 window.cpp -o window
./window 3 7 7
~~~

The last argument is a depth limit. Keep assertions enabled. A plain `lean Peel.lean` with Lean 4.35.0 checks the abstract length inductions from the geometric premises. The recurrence, moves, counting proof and validated finite cases require independent mathematical and code review. The project has a Lean checker for the general affirmative statement. We have no official score for this restricted written result.

[Local dimer dynamics in higher dimensions](https://arxiv.org/pdf/2304.10930) states the conjecture and surveys the earlier partial results. The floor description builds on [Saldanha](https://arxiv.org/abs/1912.12102). Our earlier work on [triangular strips](https://github.com/OpenRSI-Foundation/physics-commons/issues/253) used a fixed window at one end. In this geometry we keep distinct components at each cut and the possible one-edge changes of their exits. The resulting two-cap argument gives a path count as well as connectivity.
