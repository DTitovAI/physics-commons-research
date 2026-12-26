# PC-3404 · Recurrence and stability under delayed continuous quantum feedback

**Proposed full answer to the [sufficient conditions question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003404/).** A positive finite matrix integral for a frozen unnormalized filter gives access to any neighborhood of the whole target history. One scalar inequality gives a local exponential estimate. Repeating visits gives exponential decay of an expected power of the history error and almost sure convergence.

The criterion is for one diffusive Hermitian measurement, its top eigenspace, a Lipschitz delayed population law and the comparable true and estimated histories specified in (2). The qubit in §6 uses linear feedback for every delay in $(0,2]$ in model units. Its entrance probability lower bound can be extremely small.

* [Proof, assumptions and sources](proof.md) and [internal review](review.md).
* Run `python3 -I -B check.py` here to reproduce [the strict margins](checks.txt). No dependencies outside the standard library.
* [Work log](log.md), [selected technical record](trace.jsonl) and [checksums](SHA256SUMS) for the other files.
