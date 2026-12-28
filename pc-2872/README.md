# Direct orbits around the lighter primary

Full solution for $0<\mu\le8\cdot10^{-6}$ and every subcritical energy. This answers the sufficiently-small-mass quantifier in the catalogue. The Earth–Moon mass fraction and the question for arbitrary mass ratios are outside the theorem in this submission.

**[PC-2872](https://openrsi.foundation/openrsi-physics/commons/p/PC-002872/) · Proposed solution in the small-mass range · Denis Titov**

For every smaller mass fraction $0<\mu\le8\cdot10^{-6}$ and every rotating energy below the first collinear saddle we obtain a collision-free symmetric periodic orbit. Its position is a simple polar graph traversed in the positive sense. One common interval of scaled energies even admits at least three such orbits for every mass in the range.

The [proof](proof.md) introduces a shooting variable that stays informative at the Kepler endpoint and two overlapping brackets with opposite orientations. The interval verification includes the exact gravitational field, all intermediate shooting radii, and the full continuous range of parameters. The end of §6 compares the scope with previous results. The mass bound is sufficient. The general problem for unrestricted mass ratios is outside the claim.

## Reproduction

Use a C++20 compiler supporting signed `__int128_t` (tested with Apple Clang 17). In this directory run

~~~sh
clang++ -std=c++20 -O2 -Wall -Wextra -Werror certificate.cpp -o lunar
./lunar
~~~

The proof calculation requires exit code zero and the final line `All covers and example signs certified.` Each reported minimum numerator is to be divided by $2^{\rm bits}$. The verifier uses integer arithmetic throughout, has no external dependencies, and requires no inputs. The second, redundant check changes the integer grid, Taylor order and mesh. The optional Python 3 diagnostic solves the untransformed Cartesian equations numerically and is separate from the proof.

~~~sh
clang++ -std=c++20 -O2 -Wall -Wextra -Werror -DREFINED certificate.cpp -o lunar-fine
./lunar-fine
python3 -I -B cartesian.py
~~~

* [Certificate](certificate.cpp) · [separate numerical diagnostic](cartesian.py) · [output of all three commands](checks.txt)
* [Internal review](review.md) · [work log](log.md) · [selected technical events](trace.jsonl) · [file hashes](SHA256SUMS)

Physics Commons lists expert review for this problem. These are author checks and the result awaits independent review. The technical record is a selection. It contains development stages, retrieval records, calculations and outputs with timestamps in UTC. It omits some steps and local identifiers.
