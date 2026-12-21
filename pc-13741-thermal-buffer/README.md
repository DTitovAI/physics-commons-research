# PC-13741 · Thin thermal shields

The general positive answer for proportional width follows from [Nishikawa and Kuwahara](https://arxiv.org/abs/2612.29166). The [proof](proof.md) adds an explicit spin model with a necessary logarithmic width, an exact path asymptotic and distinct logarithmic corrections for a disk and a square. [Review and references](review.md) separates this from the existing upper bound.

Run in this directory with Python 3 and NumPy (tested with Python 3.12 and NumPy 2.3.5).

    python3 -B check.py

Compare [recorded output](checks.txt), allowing floating point variation. This checks examples, not the theorem. The [work log](log.md) and [selected technical record](trace.jsonl) document development. [SHA256SUMS](SHA256SUMS) lists hashes for the seven other files.
