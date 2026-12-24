# PC-6554 · Finite positive simplex weights for overlapping rank-one design operators via a compressed dual SDP

**Proposed full solution.** Whole problem as posed for a stated class. Rank-one operators with spanning and possibly repeated output directions, a positive definite quadratic field block and a nominal solution with all local responses nonzero. Efficient enumeration for fixed output dimension or known output blocks of bounded dimension.

The supremum over all finite sets of strictly positive weights equals a finite SDP optimum. For any positive tolerance, at most binomial(d, m−1) weights attain the full dual bound within that tolerance. With output blocks the bound is the sum of the local counts, and independent bounded-size modules require only a linear number of bounded-size solves.

The proof compresses dual certificates directly, including directions on sign walls. A rational interior correction recovers positive simplex coordinates even on inactive controls. Selection is polynomial for rational data under the stated dimension conditions. Dense weight output can still cost quadratic space. The estimate is relative to the all-weight dual. The physical relaxation gap remains uncontrolled in general.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The code checks certificate identities and losses in exact examples. It does not implement a general-purpose SDP optimizer. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-6554](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6554) · [Angeris, Section 3.2](https://arxiv.org/pdf/2208.04411#page=14) · [Sagnol, Definition 3 and Theorem 7](https://www.zib.de/userpage/sagnol/uploads/cvx/chapter5_ellipsoid.pdf)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The accompanying record is a partial selection of technical events and file snapshots with UTC times. Personal paths are removed. It is not a full session export.
