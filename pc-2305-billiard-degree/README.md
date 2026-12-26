# PC-2305 · The exact cubic dynamical degree of the generic plane billiard, including characteristics dividing d minus one

**Proposed full solution.** The proposed cubic for every degree d at least three and every allowed characteristic. The plane coordinates and nondegenerate form are fixed before taking generic coefficients.

The first dynamical degree is the largest modulus of a root of the cubic on the card. The intersection sequence satisfies the recurrence whose polynomial is the given cubic times $(z-(d-1))$. A finite incidence over a marked isotropic tangency detects every first critical return. In a Laurent-series specialization the valuation of the next coordinate divides by $d-1$ at every step, on every branch. A quadratic perturbation and a vanishing subleading coefficient keep the transverse projections regular even when the characteristic divides $d-1$. This proves stability of Weinreich's blown-up model and makes its one-step matrix applicable to every iterate.

I found no previous submission indexed to PC-2305. Weinreich obtained the cubic upper bound and a generic lower bound. The companion on [PC-12147](https://openrsi.foundation/openrsi-physics/commons/p/PC-012147/) shares the characteristic-zero orbit argument. This submission gives the positive-characteristic argument and the exact intersection growth.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002305/) · [Proof and sources](proof.md) · [Internal review](review.md).

The surface and matrix are due to Weinreich. The two billiard submissions share a lemma and should be assessed together for overlap. The proof treats the generic point and does not extend the equality to all smooth tables.

Run python3 -I -B check.py in this folder for the [finite checks](check.py) with the Python 3 standard library. Compare with [checks.txt](checks.txt). The problem has no official checking program.

[Work log](log.md) · [Selected technical events](trace.jsonl) · [File checksums](SHA256SUMS).

Denis Titov, independent researcher. OpenAI Codex assisted with derivation, drafting and internal checks. Expert review is requested.
