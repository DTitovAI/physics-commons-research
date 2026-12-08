# PC-3707 · A common cycle expansion for analytic Schwinger–Dyson observables on affine complexified lattices with crossing zeros

I give a higher-dimensional representation under explicit test-space and integrability hypotheses on smooth affine complexifications, including products of complex special linear groups with coupled regular actions and simple normal crossing zero divisors of arbitrary positive integer multiplicities. One coefficient vector represents an entire growth class and sums of individual simple drift poles, and absolute integrability of this class is equivalent to an explicit tail condition. The proof identifies the unrestricted-field quotient with relative twisted cohomology, uses the existing exponential period comparison, then proves the analytic extension and automatic continuity.

The claim concerns the requested theorem with specified conditions, including the noncompact gauge example in Section 5. The relative period comparison is existing work. This does not deduce the first-order SD identities from stationarity, decide which contour the dynamics selects, or cover arbitrary singular zero endpoints, discontinuous functionals or arbitrary heavy tails. The tests are integral checks, not a Langevin simulation.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Use Python 3.10 or newer with NumPy. The script compares two quadrature resolutions in each example and checks the period matrix, analytic insertions, gauge integrals and exponential filter. The cohomology comparison and continuity argument require reading the proof. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Salcedo and Seiler, one-variable theorem](https://arxiv.org/abs/1809.06888) and the [lattice sign-problem review](https://arxiv.org/abs/2604.24290).
- [Commelin, Habegger and Huber, Sections 6.3, 9 and 10 in this version](https://home.mathematik.uni-freiburg.de/arithgeom/preprints/huber-exp.pdf).
- [Hien, absolute period pairing, Theorem 5.2](https://arxiv.org/abs/0803.3463).
