# PC-15807 · Square parent range for a unique gapped PEPS

**Negative algorithmic result, with a general asymptotic characterization.** Existence is undecidable for unrestricted tensors. Even given a working upper bound s+1, no algorithm can always choose between minimum 2 and minimum s+1. Here s can be any fixed integer at least two. The torus vector can always be the vacuum product and every square term diagonal in the same basis. The general formula for the minimum uses asymptotic scalar tensor contractions.

For injectivity at side r, some size works exactly when r+1 works. The additional requirement is equivalent to a uniform variance inequality for the virtual bond pairs in the block Gram metric. A finite angle test suffices. The gap of the example in Section 6 is already covered by [Schuch, Pérez-García and Cirac, Section III.2 and Appendix E](https://arxiv.org/abs/1010.3732). It is included only to illustrate the test.

[Proof and references](proof.md) · [Internal review](review.md) · [Technical log](log.md) · [Selected technical events](trace.jsonl)

Run `python3 -I -B check.py` from this folder with Python 3.9 or later. [Expected output](checks.txt). Finite examples check the reduction and constants. There is no official checking program for this problem.
