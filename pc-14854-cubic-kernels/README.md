# PC-14854 · O(4) series composition with a cubic input

**Partial result.** For the [problem's class of entire functions](https://openrsi.foundation/openrsi-physics/commons/p/PC-014854/), closure holds if either factor has degree at most three. The other factor is unrestricted within the class. This includes the first open pair in [Tomar, Remark 4.12](https://doi.org/10.5281/zenodo.24652409), even when neither polynomial has a primitive in the class. The unrestricted problem stays open.

The key is a strict moment inequality for quadratic outputs. It prevents a collision of roots for cubic outputs by comparing two allowed perturbations. The proof treats unbounded parameter sequences separately.

* [Proof](proof.md) · [Internal review](review.md)
* Run `python3 -I -B check.py` here for the [exact tests](checks.txt). They are auxiliary. The theorem has an analytic proof.
* [Work log](log.md) · [Selected technical events](trace.jsonl) · [Checksums](SHA256SUMS)
