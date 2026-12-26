# PC-14852 · A spin field and a free field on one chain of blocks

**Proposed full solution.** The two continuum laws in the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014852/) are mutually singular. On a single nested chain, at depths 2, 4, 8, ... , test whether the length of the block average eventually stays within the fourth root of the depth of its spin-law median. This happens almost surely for the spin field and almost surely fails for the Gaussian field.

The [proof](proof.md) is analytic. It only assumes the stated block-average law exists as a limit. It works for every converging sequence of the hard-spin laws with a common terminal radius. It does not construct a continuum limit or address an ordinary nonhierarchical lattice.

[Garban and Kupiainen, §6(2)](https://arxiv.org/abs/2502.02554) suggest singularity. The earlier Gawędzki–Kupiainen construction is background for the question. The proof uses the specified covariance and hard constraint directly. In particular it does not assume an observable block average is itself a spin of fixed length.

See [review](review.md) and [log](log.md). Run `python3 -I -B check.py` with Python 3.9 or newer from this directory. Only standard libraries are used. [Expected output](checks.txt) covers finite identities. The infinite argument requires mathematical review. [Selected technical events](trace.jsonl) include superseded drafts. Use proof.md for the final argument.
