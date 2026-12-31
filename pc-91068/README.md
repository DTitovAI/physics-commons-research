# PC-91068 · Corrected lower bound of 18

The corrected bound is $18\le N_{\min}\le24$ without an orbit or distinct-site assumption. The rank-17 projection forces zero off-diagonal kernel at 17. I use [Schuture’s correction and replacement certificate](https://github.com/OpenRSI-Foundation/physics-commons/issues/11012#issuecomment-8213203681) to rule out 17 by exact rational Bernstein subdivision. My earlier exclusion of 18 relied on an unjustified fifth moment and is withdrawn. The upper bound is due to Zhang and Cui.

[Proof](proof.md) · [Record](log.md) · [Verification](review.md)

Run `python3 -IB check.py` and `python3 -IB crosscheck.py` in this directory with Python 3.9 or later. Compare to [checks.txt](checks.txt). All arithmetic in these tests is exact. The historical [technical selection](trace.jsonl) predates the correction.
