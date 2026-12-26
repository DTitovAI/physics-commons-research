# PC-5490 · A disk spectrum with only one eigenvalue

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-005490/) · [Proof](proof.md) · [Internal review](review.md)

**Proposed full solution on the specified invariant space.** The derivative around the multiscale cat fixed point has the entire closed unit disk as spectrum and only zero as eigenvalue. It is power bounded. From step $r+2$ on, the response on the first $r$ positive outputs is completely determined by a single affine transport of the first marginal. This separates the spectral question in §4.3 of [Mailybaev and Moriconi](https://arxiv.org/abs/2602.24221) from the decay of individual measurements.

The kernels are weakly continuous in the input with the uniform total-variation norm. Finite cutoff differences for $N\ge1$ belong to this space and have norm 2. Their finite-coordinate linear responses vanish against fixed continuous tests for fixed i.i.d. absolutely continuous noise. The decay can be arbitrarily slow. A bounded Borel example explains why the input condition matters.

Run `python3 -I -B check.py` with Python 3. The [code](check.py) checks finite algebraic identities in the proof. [Expected output](checks.txt) · [Work log](log.md) · [Selected technical events](trace.jsonl) · [Digests](SHA256SUMS). The problem is designated for expert assessment. There is no official checking program.
