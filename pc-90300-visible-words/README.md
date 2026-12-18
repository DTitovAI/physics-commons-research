# PC-90300 · Adaptive Majorana estimation with persistent memory

At fixed accuracy $1/8$, for every memory size of $k$ qubits from zero to $2n$, we obtain the sharp worst-case order
$$
 \Theta\left(\frac{n^4}{n^2+k^4}\log n\right)
$$
for adaptive Clifford protocols, even with $O(\sqrt n+k)$ extra Pauli rotations per round. A more general source-support condition suffices. At register dimension $n^3$ the order in this class is $n^2\log n$.

This is a partial answer to [PC-90300](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90300). Section 7 tests the failure of the support argument for unrestricted channels. Sections 8 and 9 prove an entropy estimate for arbitrary instruments and show why an additional term in it matters.

## Files and reproduction

1. Read [the written argument](proof.md) and [the literature comparison and internal review](review.md).
2. From this directory run `python3 -I check.py` with Python 3.9 or later, standard library only, assertions enabled. Compare [the output](checks.txt). Computations are checks of finite instances.
3. In a compatible Mathlib project with Lean 4.35.0, put [Bounds.lean](Bounds.lean) in the working directory and run `lake env lean Bounds.lean`. The [report](lean-report.txt) covers the stated arithmetic lemmas only.
4. Check the other nine files with `shasum -a 256 -c SHA256SUMS`. [Work log](log.md) and [selected technical events](trace.jsonl) give the development record.

OpenAI Codex assisted with research, derivation, drafting, implementation and internal checks. The full written argument is submitted for independent verification.
