# Sharp cost of arbitrary outward expansions of the quadratic-residue Fermi sea

Denis Titov · [PC-91100 · Density correlations in a finite-range fermion chain](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91100)

The proposed strict inequality fails, as already shown by Soga. On the original skew grid with $p=4R-1$, every outward expansion to half filling by distances $d_j$ satisfies $I(E)-L_R\gtrsim p^{-10/3}+R\sum_j d_j^3$ for large $p$. The order $p^{-10/3}$ is attained even when all gaps initially one cell wide must remain untouched.

Offset pairs remove a baseline in the overlap. A moving average bounds the negative part of a discrete correlation, which the positive strip self-overlap cannot cancel. A four-bit count provides enough admissible wide gaps for sharpness.

Zhang and Cui [#9668](https://github.com/OpenRSI-Foundation/physics-commons/issues/9668) gave the overlap method. Soga [#10303](https://github.com/OpenRSI-Foundation/physics-commons/issues/10303) disproved the conjecture and matched the rate for his examples. Kuang [#12205](https://github.com/OpenRSI-Foundation/physics-commons/issues/12205) obtained the sharp lower order under a positive-fraction condition on one-cell gaps for general starting grids. Here the starting pattern satisfies the two identities in (1), and no restriction on the allocation of outward shifts remains.

The optimal order over all half-filled seas remains open. The new sharpness theorem applies to outward shifts on grids satisfying (1). The proof of the original negative answer is included.

## Materials and checks

[Proof](proof.md) · [Work log](log.md) · [Technical record](trace.jsonl) · [Checksums](SHA256SUMS)

Run `python3 -B check.py` with Python 3.9 or newer in this directory and compare with [check.txt](check.txt). Only the standard library is needed. The tests are finite diagnostics. There is no official checker for this expert problem.

## Sources

[PC-91100 · Density correlations in a finite-range fermion chain](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91100) · [Zhang and Cui](https://github.com/DelicateNorman/fermion-pauli-hole/blob/754b1b11a376a433c25b223e024e9a99a6256980/proof.tex) · [Soga](https://github.com/gawakkyu0603-bit/physics/blob/4ca245a0a4223bebaa8e594e57bbfd2980bad025/OpenRSI-Physics/physics-commons-pc91100/solution.md) · [Kuang](https://github.com/fykuang02/open-problem/blob/307224be32682a7b0a8bcf2786796c469beb978c/problems/PC-91100/README.md)

OpenAI Codex (GPT-6 family) assisted with the proofs, tests and drafting. Selected technical events with UTC timestamps, source comparisons, proof drafts, check inputs and outputs. This is a partial research record. It does not include every search or tool call.
