# Problem 77 · Chaotic transport with arbitrary winding

**A new transport theorem for mathematical review.** In the equal-amplitude ABC field, a single tracer can track any prescribed path of sufficiently low speed to within bounded spatial error for all time. In turns per time this includes every coordinate speed up to $0.06317$. There is exponential multiplicity even at fixed winding. Neither the size of a typical tracking error nor a positive volume of such initial conditions is asserted.

1. [Main theorem and proof](proof.md) gives the time estimates, winding construction and tracking argument.
2. [Interval certification](certification.md) details the rigorous enclosure. [Entropy](entropy.md), [counts under constraints](abundance.md) and [stability under changes of the field](robustness.md) give extensions.
3. [Earlier work and scope](sources.md) distinguishes this extension from the first-return goal already achieved in [issue 292](https://github.com/OpenRSI-Foundation/physics-commons/issues/292). No new official score is claimed.

## Replay

Run in a fresh copy of this directory with Python 3, assertions enabled, and C++17 on a platform supporting signed 128-bit integers and arithmetic right shift. The two builds use the same underlying implementation.

~~~sh
c++ -std=c++17 -O3 cert.cpp -o regular
./regular < arcs.txt
c++ -std=c++17 -O2 -DFINER -fsanitize=undefined -fno-sanitize-recover=undefined cert.cpp -o fine
./fine < arcs.txt
python3 -IB audit.py ./regular
python3 -IB replay.py
~~~

Compare [regular output](regular.txt), [smaller steps](fine.txt) and [audit output](audit.txt). The [data](arcs.txt) and [integer checker](cert.cpp) suffice for the passage bounds. [Arithmetic and negative controls](audit.py) also check constants used in the proof. [Technical record](actions.jsonl), [log](log.md) and [text reconstruction](replay.py) document the selected UTC development steps.

### Optional regeneration of candidates

The floating-point search is separate from validation. [Candidate code](search.py) starts from two selected numerical line hits and a periodic seed, uses [the integrator](field.cpp) and writes a new integer table. On the development platform with NumPy it reproduces the data byte for byte. Compilers, linear algebra libraries and eigenvector conventions can affect the generated file. Validate any new file afresh. Only the supplied integer file is the input to the reported proof.

~~~sh
c++ -std=c++17 -O3 -ffp-contract=off -dynamiclib field.cpp -o field.dylib
python3 -IB search.py ./field.dylib regenerated.txt
cmp regenerated.txt arcs.txt
~~~

On a system using ELF, substitute the shared library options appropriate to the compiler, for example the flags -shared -fPIC, and pass the resulting library path.
