# PC-10977 · Five outcomes in dimension 18 suffice to disprove collapse at level d

**Proposed full solution.** Does the unmodified hierarchy always give the true critical visibility at level d? The negative answer already follows from [PC-9503, #2894](https://github.com/OpenRSI-Foundation/physics-commons/issues/2894). This work reduces the size of a counterexample from dimension 60 with seven outcomes to dimension 18 with five.

For each finite level $k\ge 2$ the proof specifies a rational five-outcome POVM $M^{(k)}$ on $\mathbb C^{18}$ with $H_k(M^{(k)})=1>t(M^{(k)})$. Taking $k=d=18$ answers the question. The construction extends to every dimension at least 18 and every outcome count at least five. Orthogonality forces two identities on the possible hidden subspaces. They imply a nonnegative linear test on the relevant section of the simulable set. A truncated functional positive on squares gives every lifted block, yet makes the test strictly negative.

The input may depend on the level. The result is compatible with asymptotic completeness at a fixed input. No minimality, useful numerical separation margin or new obstruction to arbitrary semidefinite representations at this smaller size is claimed.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The checker verifies the embedding and all 25 polynomial matrix product identities with exact arithmetic, tests the separator on a finite complex grid, and checks the low moment blocks and scaling bounds at sample levels. The proof establishes positivity and separation without expanding the exponential tensor array. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-10977](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10977) · [PC-9503, #2894](https://github.com/OpenRSI-Foundation/physics-commons/issues/2894) · [pinned proof, Theorem 2](https://github.com/DTitovAI/physics-commons-research/blob/78a4b4f2cea0639be135958d4938c5a9c7340966/pc-9503-projective-obstruction/proof.md) · [Brinster et al., Conjecture 4 and Eqs. (18)–(21)](https://arxiv.org/pdf/2511.04446#page=6) · [Li et al., Appendix B](https://arxiv.org/pdf/2606.06204#page=7) · [Choi–Lam form, Eq. (1.3)](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-odd-powers-of-nonnegative-polynomials-that-are-not-sums-of-squares/7C4BAF1C7EBA17DE741C36DB40691412)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The accompanying record is a partial selection of technical events and file snapshots with UTC times. Personal paths are excluded. Explicit redactions are marked. It is not a full session export.
