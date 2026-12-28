# PC-2872 · Second implementation for the all-mass lunar-orbit certificate

Denis Titov, independent researcher, with OpenAI Codex.

This directory supplements [submission 12173](https://github.com/OpenRSI-Foundation/physics-commons/issues/12173) for [PC-2872](https://openrsi.foundation/openrsi-physics/commons/p/PC-002872/). It tests the same existence claim in the planar circular restricted three-body problem, $0<\mu\le1/2$ and $E<E_1(\mu)$. The two runs here reproduced the signs and regularity for the complete parameter set of [the original finite lemma](https://github.com/DTitovAI/physics-commons-research/blob/a7a2b25ec20e15d2027ee5388d0010092a382326/pc-2872-all/proof.md). This is an internal check. The theorem and scope are unchanged.

**Start with the [analytic checks and enclosure argument](verification.md).** Sections 2, 4 and 6 cover the saddle bound, the exact low-energy value $Z(\pi)=\pi(R-1)$ and the simultaneous parameter limits. Section 5 derives a shifted flight variable with coefficient $4/3$. Section 7 states the arithmetic contract and the argument for every integration step.

### Reproduce from source

From this directory, with Clang supporting C++20 strict floating point on an IEEE binary64 target, Python 3.9+ and a POSIX shell, run

~~~sh
sh replay.sh ./fresh
~~~

Use a fresh output directory each time. The script compiles the programs, performs both integrations from scratch, checks the new covers and compares their contents with the records. No input partition, old executable, external library or network connection is used. The diagnostics also mutate copies of a recorded cover in memory to test rejection. Recorded environment is Apple Clang 17.0.0 arm64 and Python 3.9.6. Fast math, fused multiply-add contraction, excess precision, flushing subnormals and reassociation are outside the arithmetic contract. A difference in a file comparison requires investigation even if every enclosure passed. See [replay.sh](replay.sh) for the exact options.

For an individual pass in a separate working directory, the equivalent commands from this source directory are

~~~sh
mkdir ./single
clang++ -std=c++20 -O3 -Wall -Wextra -Werror -ffp-model=strict -ffp-contract=off check.cpp -o ./single/cert
./single/cert ./single/cover.txt 10 72 26
python3 -IB audit.py ./single/cover.txt
~~~

The second configuration uses `12 89 31`. An optional final row index 0–5 runs a partial diagnostic only. A complete run must print `PASS all rectangles` and return zero. The exact audit alone does **not** check integration inequalities or prove that a preexisting output file is authentic. Recompile and run the solver.

### Files and interpretation

* [enclose.hpp](enclose.hpp) implements binary64 intervals, real centers with three shared linear coefficients, and scalar remainder radii. [orbits.hpp](orbits.hpp) implements the field expressions and series evaluation. [check.cpp](check.cpp) controls the parameter tree, exclusion test, step enclosures, crossing and sign checks.
* [audit.py](audit.py) checks the entire cover and every energy exclusion by exact rational polynomial positivity. It also checks the two dyadic numbers enclosing $\pi$ and the analytic constants used in the reduction. [Audit output](audit.txt).
* [probe.cpp](probe.cpp) and [diagnostics.py](diagnostics.py) compare 378 Taylor coefficients through order six with rational series from polar and unshifted second-order equations. The latter use direct difference expressions and binomial powers. These diagnostics also test affine enclosures, initial states and rejection of damaged evidence. [Diagnostic output](diagnostics.txt).
* [Run A](results-a.txt) and [tree A](cover-a.txt) use order 10, 72 steps per half turn, and 26 steps per unit of regularized time. [Run B](results-b.txt) and [tree B](cover-b.txt) use order 12, 89 and 31 respectively. Both configurations are runs of the second implementation.
* [Technical record](log.md), [selected events](trace.jsonl) and [SHA-256 manifest](SHA256SUMS). The technical record is selective. It contains technical observations, source snapshots and outputs, with no claim to be a complete session export.

### Reading the output

The first line of each tree specifies the order and two step counts. Each subsequent line starts with a row index, a task (`-1` left sign, `1` right sign, `0` whole radius interval), and a path rooted at `r`. Digits `0,1` select the lower and upper halves of the energy coordinate $\eta$, `2,3` split the mass coordinate $d$, and `4,5` split $R$. `E` records an excluded leaf and the bisection slack. `I` records a successful integration with its number of steps, possible-hit tubes, smallest domain slack, lower bound on transversality and signed margin. A value of 100 is a placeholder for an unused bound. The summary's `splits` counts rejected parent attempts by guard number, followed by subdivision. Only the certified leaves of the complete trees are used.

Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
